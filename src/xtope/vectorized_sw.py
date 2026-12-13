"""
Vectorized Smith-Waterman using NumPy.

Aligns one query against all database sequences simultaneously using
element-wise array operations, replacing the sequential k-mer filter +
per-pair SW pipeline.

Memory budget at 100k sequences (max_len=150):
    db_matrix:  15 MB   (100000, 150) int8
    db_mask:    15 MB   (100000, 150) bool
    DP state:  180 MB   3 × (100000, 150) float32
    Total:    ~170 MB
"""

import time
import datetime
import math
from dataclasses import dataclass
from typing import Callable

import numpy as np

from .sw_fallback import _BLOSUM62_RAW
from .evalue import (
    get_karlin_altschul_params,
    compute_bit_score as _compute_bit_score_scalar,
    format_evalue,
)
from .ra_diagonal_filter import RADiagonalFilter
from .physicochemical import physicochemical_similarity


# ------------------------------------------------------------------ #
#  Amino acid encoding + BLOSUM62 matrix                              #
# ------------------------------------------------------------------ #

_AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
AA_TO_INT: dict[str, int] = {aa: i for i, aa in enumerate(_AA_ORDER)}
_UNKNOWN = len(_AA_ORDER)  # index 20 — for any non-standard residue


def _build_blosum62_array() -> np.ndarray:
    """Parse the raw BLOSUM62 text into a (21, 21) float32 array.

    Stored as float32 so that substitution score lookups via fancy indexing
    produce float32 arrays directly, avoiding a per-iteration int8→float32
    cast in the inner loop.

    Row/column 20 is the unknown residue, scoring 0 against everything.
    """
    lines = [line for line in _BLOSUM62_RAW.strip().splitlines() if line.strip()]
    headers = lines[0].split()
    n = len(headers)  # 20

    mat = np.zeros((n + 1, n + 1), dtype=np.float32)
    for row_idx, line in enumerate(lines[1:]):
        parts = line.split()
        for col_idx in range(n):
            mat[row_idx, col_idx] = int(parts[col_idx + 1])

    # Row/col 20 stays zero (unknown residue)
    return mat


BLOSUM62 = _build_blosum62_array()


def encode_sequence(seq: str) -> np.ndarray:
    """Encode an amino acid string as an int8 array of indices into AA_TO_INT."""
    return np.array([AA_TO_INT.get(aa, _UNKNOWN) for aa in seq.upper()], dtype=np.int8)


# ------------------------------------------------------------------ #
#  Encoded database                                                   #
# ------------------------------------------------------------------ #

@dataclass
class EncodedDB:
    """Padded integer-encoded database ready for vectorized SW."""
    matrix: np.ndarray    # (N, max_len) int8
    mask: np.ndarray      # (N, max_len) bool — True where real residue
    ids: list[str]        # row order
    lengths: np.ndarray   # (N,) int32 — real length per sequence
    max_len: int


def encode_database(sequences: dict[str, str]) -> EncodedDB:
    """Convert {id: sequence} to a padded integer matrix.

    Args:
        sequences: Mapping of antigen ID to stripped amino acid sequence.

    Returns:
        EncodedDB with all sequences encoded and zero-padded to uniform length.
    """
    ids = list(sequences.keys())
    n = len(ids)
    if n == 0:
        return EncodedDB(
            matrix=np.empty((0, 0), dtype=np.int8),
            mask=np.empty((0, 0), dtype=bool),
            ids=[],
            lengths=np.empty(0, dtype=np.int32),
            max_len=0,
        )

    seqs = [sequences[sid] for sid in ids]
    lengths = np.array([len(s) for s in seqs], dtype=np.int32)
    max_len = int(lengths.max())

    matrix = np.zeros((n, max_len), dtype=np.int8)
    mask = np.zeros((n, max_len), dtype=bool)

    for i, seq in enumerate(seqs):
        encoded = encode_sequence(seq)
        slen = len(encoded)
        matrix[i, :slen] = encoded
        mask[i, :slen] = True

    return EncodedDB(matrix=matrix, mask=mask, ids=ids, lengths=lengths, max_len=max_len)


# ------------------------------------------------------------------ #
#  Core vectorized SW                                                 #
# ------------------------------------------------------------------ #

@dataclass
class ScoringResult:
    """Results from score_one_vs_all, including contiguous match tracking."""
    raw_scores: np.ndarray       # (N,) float32 — raw SW scores
    max_consec: np.ndarray       # (N,) int16 — longest qualifying run, or 0
    consec_end_qi: np.ndarray    # (N,) int32 — query end position of best run
    consec_end_tj: np.ndarray    # (N,) int32 — target end position of best run


# Default BLOSUM62 threshold for "highly similar" residue pairs.
# BLOSUM62 >= 4 captures identical matches and very conservative
# substitutions (e.g. I:I=4, L:L=4, V:V=4, but V:I=3 would not count).
CONSEC_SIMILARITY_THRESHOLD = 4

# Minimum contiguous run length to trigger position tracking and to
# count as an independent hit. Calibrated on 500-sequence benchmark:
#   >= 4: 7,009 consec-only hits (mostly 4aa random noise)
#   >= 5:   382 consec-only hits (still noisy)
#   >= 6:    29 consec-only hits (4 genuine family pairs, 25 background)
#   >= 7:     5 consec-only hits (4 genuine, 1 background)
# Default of 6 balances sensitivity (rescues short epitope pairs SW
# misses) with specificity (few false positives from random matches).
MIN_CONSEC_LEN = 6


def score_one_vs_all(
    query: np.ndarray,
    targets_matrix: np.ndarray,
    targets_mask: np.ndarray,
    gap_open: int = 10,
    gap_extend: int = 1,
    consec_threshold: int = CONSEC_SIMILARITY_THRESHOLD,
    min_consec_len: int = MIN_CONSEC_LEN,
) -> ScoringResult:
    """SW-align one query against a set of target sequences simultaneously.

    Uses affine gap penalties with full vectorization. The E matrix (gap in
    target / horizontal gap) has a left-to-right dependency within each row
    that prevents pure element-wise computation. We handle this with a
    column-wise loop over max_len positions — each step is a vectorized
    operation across all N sequences, so the effective Python overhead is
    O(m × max_len) cheap NumPy calls, not O(m × max_len × N).

    The caller controls which sequences are passed in. For upper-triangle
    computation, only sequences with index > query_index need to be included,
    so the arrays shrink as the pipeline progresses — nearly halving total work.

    Also tracks contiguous runs of highly similar residues along alignment
    diagonals. This serves as an independent detection channel for short
    shared epitopes that may score below the SW normalised threshold.

    Args:
        query: int8 array of encoded query residues (length m).
        targets_matrix: (N, max_len) int8 array of encoded target sequences.
        targets_mask: (N, max_len) bool array — True where real residue.
        gap_open: Gap opening penalty (positive value, applied as negative).
        gap_extend: Gap extension penalty (positive value, applied as negative).
        consec_threshold: Minimum BLOSUM62 score to count as "highly similar".
        min_consec_len: Minimum run length before position tracking fires.

    Returns:
        ScoringResult with raw SW scores and contiguous match data.
    """
    n, max_len = targets_matrix.shape
    m = len(query)

    if n == 0 or m == 0 or max_len == 0:
        return ScoringResult(
            raw_scores=np.zeros(n, dtype=np.float32),
            max_consec=np.zeros(n, dtype=np.int16),
            consec_end_qi=np.zeros(n, dtype=np.int32),
            consec_end_tj=np.zeros(n, dtype=np.int32),
        )

    # DP state — only the previous row is kept.
    # Pre-allocate all working arrays once to avoid per-iteration allocation.
    H_prev = np.zeros((n, max_len), dtype=np.float32)
    H_curr = np.zeros((n, max_len), dtype=np.float32)
    F = np.full((n, max_len), -1e6, dtype=np.float32)
    diag = np.empty((n, max_len), dtype=np.float32)
    sub = np.empty((n, max_len), dtype=np.float32)
    E_col = np.empty(n, dtype=np.float32)
    tmp_col = np.empty(n, dtype=np.float32)  # scratch for E_col loop
    best = np.zeros(n, dtype=np.float32)

    # Contiguous match tracking — runs of consecutive highly similar residues
    # along alignment diagonals. Maintained cheaply every iteration; expensive
    # position tracking only fires when a run >= min_consec_len is detected.
    consec = np.zeros((n, max_len), dtype=np.int16)
    consec_shifted = np.zeros((n, max_len), dtype=np.int16)
    max_consec = np.zeros(n, dtype=np.int16)
    consec_end_qi = np.zeros(n, dtype=np.int32)
    consec_end_tj = np.zeros(n, dtype=np.int32)

    go = np.float32(gap_open)
    ge = np.float32(gap_extend)

    for i in range(m):
        # Substitution scores: BLOSUM62[query[i], target[j]] for all (n, max_len)
        sub[:] = BLOSUM62[query[i], targets_matrix]

        # Diagonal: H[i-1, j-1] — shift H_prev right by 1
        diag[:, 0] = 0.0
        diag[:, 1:] = H_prev[:, :-1]

        # Match/mismatch candidate: diag + sub → H_curr (reuse as scratch)
        np.add(diag, sub, out=H_curr)

        # F[i,j] = max(F[i-1,j] - gap_extend, H[i-1,j] - gap_open)
        # Gap in query (vertical gap) — fully parallel across j
        np.subtract(F, ge, out=F)
        np.subtract(H_prev, go, out=diag)  # reuse diag as temp
        np.maximum(F, diag, out=F)

        # H_curr = max(0, match, F) — before horizontal gap correction
        np.maximum(H_curr, F, out=H_curr)
        np.maximum(H_curr, np.float32(0.0), out=H_curr)

        # E[i,j] = max(E[i,j-1] - gap_extend, H[i,j-1] - gap_open)
        # Gap in target (horizontal gap) — left-to-right dependency.
        # Loop over columns; each iteration is vectorized across all N sequences.
        E_col[:] = -1e6
        for j in range(1, max_len):
            np.subtract(E_col, ge, out=E_col)
            np.subtract(H_curr[:, j - 1], go, out=tmp_col)
            np.maximum(E_col, tmp_col, out=E_col)
            np.maximum(H_curr[:, j], E_col, out=H_curr[:, j])

        # Zero out padded positions
        H_curr *= targets_mask

        # Track running max per sequence
        best[:] = np.maximum(best, H_curr.max(axis=1))

        # --- Contiguous match tracking ---
        # Shift previous run counts along diagonal (same direction as DP)
        consec_shifted[:, 0] = 0
        consec_shifted[:, 1:] = consec[:, :-1]

        # Padding and alanine both encode as zero. The run counter is independent
        # of H_curr, so it must also reset at the end of each real target.
        similar = (sub >= consec_threshold) & targets_mask
        consec[:] = np.where(similar, consec_shifted + 1, 0)

        # Only do expensive position lookup when a run exceeds minimum length
        if consec.max() >= min_consec_len:
            row_max = consec.max(axis=1)
            improved = (row_max >= min_consec_len) & (row_max > max_consec)
            if improved.any():
                best_j = consec.argmax(axis=1)
                max_consec = np.where(improved, row_max, max_consec).astype(np.int16)
                consec_end_qi = np.where(improved, i, consec_end_qi).astype(np.int32)
                consec_end_tj = np.where(improved, best_j, consec_end_tj).astype(np.int32)

        # Swap buffers — H_curr becomes H_prev for next iteration
        H_prev, H_curr = H_curr, H_prev

    return ScoringResult(
        raw_scores=best,
        max_consec=max_consec,
        consec_end_qi=consec_end_qi,
        consec_end_tj=consec_end_tj,
    )


# ------------------------------------------------------------------ #
#  Pipeline entry point                                               #
# ------------------------------------------------------------------ #

def _vectorized_evalues(
    raw_scores: np.ndarray,
    query_len: int,
    db_size: int,
    lambda_: float,
    K: float,
    H: float,
) -> np.ndarray:
    """Compute E-values for an array of raw scores (vectorized).

    Args:
        raw_scores: (N,) float32 array of raw SW scores.
        query_len: Length of the query sequence.
        db_size: Total database size in residues.
        lambda_: Karlin-Altschul lambda parameter.
        K: Karlin-Altschul K parameter.
        H: Relative entropy.

    Returns:
        (N,) float64 array of E-values.
    """
    # Effective lengths (scalar for query, scalar for db)
    if query_len > 0 and db_size > 0 and H > 0:
        correction_q = math.log(K * query_len * db_size) / H
        m_eff = max(int(query_len - correction_q), 1)
        correction_d = math.log(K * db_size * query_len) / H
        d_eff = max(int(db_size - correction_d), 1)
    else:
        m_eff = max(query_len, 1)
        d_eff = max(db_size, 1)

    # E = K * m_eff * d_eff * exp(-lambda * S)
    prefix = K * m_eff * d_eff
    evalues = prefix * np.exp(-lambda_ * raw_scores.astype(np.float64))

    # Clamp scores <= 0 to worst-case E-value
    evalues = np.where(raw_scores > 0, evalues, float(m_eff * d_eff))
    return evalues


def _vectorized_bit_scores(
    raw_scores: np.ndarray,
    lambda_: float,
    K: float,
) -> np.ndarray:
    """Compute bit-scores for an array of raw scores (vectorized).

    Args:
        raw_scores: (N,) float32 array of raw SW scores.
        lambda_: Karlin-Altschul lambda parameter.
        K: Karlin-Altschul K parameter.

    Returns:
        (N,) float64 array of bit-scores.
    """
    ln2 = math.log(2)
    lnK = math.log(K)
    bit_scores = (lambda_ * raw_scores.astype(np.float64) - lnK) / ln2
    return np.where(raw_scores > 0, bit_scores, 0.0)


def _score_physicochemical(seq_a: str, seq_b: str, evalue: float, max_evalue: float) -> dict:
    """Compute physicochemical similarity scores for one sequence pair.

    Args:
        seq_a: Stripped query sequence.
        seq_b: Stripped target sequence.
        evalue: SW E-value for this pair (used to set detection_source).
        max_evalue: Pipeline E-value threshold.

    Returns:
        Dict of physicochemical fields ready to merge into a result dict.
    """
    pc = physicochemical_similarity(seq_a, seq_b)
    sw_hit = evalue <= max_evalue
    pc_hit = pc["composite_score"] >= 0.55  # calibrated threshold (100% CONV recall, 0% BG FP)

    if sw_hit and pc_hit:
        source = "both"
    elif pc_hit:
        source = "physicochemical"
    else:
        source = "sequence"

    return {
        "hydrophobicity_corr":       round(pc["hydrophobicity_correlation"], 4),
        "charge_corr":               round(pc["charge_correlation"], 4),
        "pi_diff":                   round(pc["pi_difference"], 3),
        "hydrophobicity_cross_corr": round(pc["hydrophobicity_cross_corr"], 4),
        "charge_cross_corr":         round(pc["charge_cross_corr"], 4),
        "binary_hydro_cross_corr":   round(pc["binary_hydro_cross_corr"], 4),
        "pc_composite_score":        round(pc["composite_score"], 4),
        "detection_source":          source,
    }


def run_vectorized_pipeline(
    sequences: dict[str, str],
    store,
    gap_open: int = 10,
    gap_extend: int = 1,
    max_evalue: float = 0.01,
    resume: bool = True,
    progress_cb: Callable | None = None,
    batch_size: int = 500,
    prefilter: bool = False,
) -> dict:
    """Score all pairs using vectorized SW alignment.

    Replaces the k-mer filter + per-pair SW pipeline with brute-force
    vectorized alignment. Every pair gets a full SW score — no pre-filter,
    no missed pairs.

    When prefilter=True, uses the reduced-alphabet diagonal filter to
    skip obviously unrelated pairs. Pairs that share a short but highly
    similar region (scoring well in BLOSUM62) are force-included even if
    they don't meet the chain threshold — ensuring short epitope matches
    aren't lost.

    Args:
        sequences: {antigen_id: stripped_sequence} for all antigens.
        store: ResultsStore instance to write results into.
        gap_open: Gap opening penalty.
        gap_extend: Gap extension penalty.
        max_evalue: Maximum E-value to store a pair.
        resume: If True, skip already-completed query IDs.
        progress_cb: Optional callback(done, total, eta_str).
        batch_size: Flush results to DB every N results.
        prefilter: If True, use the RA diagonal filter (with BLOSUM62
            rescue) to skip pairs with no local similarity before SW.

    Returns:
        Dict with run statistics.
    """
    start_time = time.time()

    # Get Karlin-Altschul parameters for E-value computation
    lambda_, K, H = get_karlin_altschul_params(gap_open, gap_extend)

    # Sort sequences longest-to-shortest. This enables a key optimisation:
    # since we process the upper triangle (query_idx < target_idx), all
    # remaining targets are always shorter or equal to the current query.
    # We can shrink the array width (max_len) after each query, reducing
    # both the column loop iterations and array operation sizes.
    sorted_items = sorted(sequences.items(), key=lambda x: len(x[1]), reverse=True)
    sorted_seqs = {sid: seq for sid, seq in sorted_items}
    ids = list(sorted_seqs.keys())
    n = len(ids)

    # Compute total database size in residues for E-value calculation
    db_size = sum(len(seq) for seq in sequences.values())

    print(f"  Encoding {n:,} sequences (sorted longest -> shortest)...")
    print(f"  Database size: {db_size:,} total residues")
    print(f"  E-value threshold: {format_evalue(max_evalue)}")
    db = encode_database(sorted_seqs)

    # Build the diagonal pre-filter if requested
    ra_filter: RADiagonalFilter | None = None
    if prefilter:
        print(f"  Building reduced-alphabet diagonal filter (with BLOSUM62 rescue)...")
        ra_filter = RADiagonalFilter()
        ra_filter.add_batch(list(sorted_seqs.items()))
        print(f"  Filter indexed {len(ra_filter):,} sequences")

    # Build a lookup from ID to sorted index for the pre-filter
    id_to_idx: dict[str, int] = {sid: i for i, sid in enumerate(ids)}

    # Populate the antigens table so export_csv can JOIN on it.
    # The vectorized pipeline only receives stripped sequences, so we store
    # the stripped sequence as both 'sequence' and 'stripped' fields.
    antigen_records = [
        (sid, seq, seq, True) for sid, seq in sorted_seqs.items()
    ]
    store.upsert_antigens_batch(antigen_records)

    completed = store.get_completed_queries() if resume else set()
    if completed:
        print(f"  Resuming — {len(completed):,} queries already done")

    # Upper-triangle total: sum of (n-1) + (n-2) + ... + 1 = n*(n-1)/2
    # Each query qi compares against (n - qi - 1) targets.
    # Track progress by comparisons done, not just queries done, so the
    # ETA accounts for later queries being progressively cheaper.
    total_comparisons = n * (n - 1) // 2
    comparisons_done = 0

    total_pairs_found = 0
    total_filtered_out = 0
    batch_buffer: list[dict] = []
    done = 0

    for qi, query_id in enumerate(ids):
        targets_this_query = n - qi - 1

        if query_id in completed:
            done += 1
            comparisons_done += targets_this_query
            continue

        query_encoded = db.matrix[qi, :db.lengths[qi]]

        # Only score against sequences with index > qi (upper triangle).
        # NumPy slicing creates a view — no data is copied.
        target_start = qi + 1

        # Because sequences are sorted longest->shortest, the longest
        # remaining target is at index target_start. Its length gives
        # the effective max_len — all columns beyond that are padding
        # zeros that we can skip entirely.
        if target_start < n:
            effective_max_len = int(db.lengths[target_start])
        else:
            effective_max_len = 0

        # --- Pre-filter: select which targets to score ---
        if ra_filter is not None and targets_this_query > 0:
            # Query the diagonal filter (includes BLOSUM62-rescued pairs)
            passing_ids = ra_filter.query(
                sorted_seqs[query_id], exclude_id=query_id,
            )
            # Only keep targets in the upper triangle (index > qi)
            passing_indices = []
            for pid in passing_ids:
                idx = id_to_idx.get(pid)
                if idx is not None and idx > qi:
                    passing_indices.append(idx - target_start)
            passing_indices.sort()

            if not passing_indices:
                # No targets passed the filter — skip SW entirely
                done += 1
                comparisons_done += targets_this_query
                total_filtered_out += targets_this_query
                continue

            # Build filtered sub-arrays for the passing targets
            passing_arr = np.array(passing_indices, dtype=np.int64)
            targets_matrix = db.matrix[target_start:, :effective_max_len][passing_arr]
            targets_mask = db.mask[target_start:, :effective_max_len][passing_arr]
            target_lengths_filtered = db.lengths[target_start:][passing_arr]
            total_filtered_out += targets_this_query - len(passing_indices)
        else:
            targets_matrix = db.matrix[target_start:, :effective_max_len]
            targets_mask = db.mask[target_start:, :effective_max_len]
            target_lengths_filtered = db.lengths[target_start:]
            passing_indices = None  # sentinel: no filtering applied

        result = score_one_vs_all(
            query_encoded, targets_matrix, targets_mask, gap_open, gap_extend,
        )

        # Compute E-values and bit-scores (vectorized)
        query_len = int(db.lengths[qi])
        min_lengths = np.minimum(query_len, target_lengths_filtered)

        evalues = _vectorized_evalues(
            result.raw_scores, query_len, db_size, lambda_, K, H,
        )
        bit_scores = _vectorized_bit_scores(result.raw_scores, lambda_, K)

        # A pair is a hit if it passes the E-value threshold OR has a
        # contiguous run of highly similar residues >= min_consec_len.
        # This makes contiguous match detection an independent channel
        # that can rescue short-epitope pairs missed by SW.
        evalue_hit = evalues <= max_evalue
        consec_hit = result.max_consec >= MIN_CONSEC_LEN
        hit_mask = (evalue_hit | consec_hit) & (min_lengths > 0)
        hit_indices = np.nonzero(hit_mask)[0]

        query_seq = sorted_seqs[query_id]

        for ri in hit_indices:
            # Map back to global index
            if passing_indices is not None:
                ti = target_start + passing_indices[int(ri)]
            else:
                ti = target_start + int(ri)

            target_id = ids[ti]
            ev = float(evalues[ri])

            consec_len = int(result.max_consec[ri])
            end_qi = int(result.consec_end_qi[ri])
            end_tj = int(result.consec_end_tj[ri])
            start_qi = end_qi - consec_len + 1
            start_tj = end_tj - consec_len + 1

            # Physicochemical scoring on the full stripped sequences
            pc_fields = _score_physicochemical(
                query_seq, sorted_seqs[target_id], ev, max_evalue
            )

            batch_buffer.append({
                "query_id": query_id,
                "target_id": target_id,
                "raw_score": int(result.raw_scores[ri]),
                "bit_score": round(float(bit_scores[ri]), 1),
                "evalue": ev,
                "query_length": query_len,
                "target_length": int(target_lengths_filtered[ri]),
                "aligned_region_len": int(min_lengths[ri]),
                "consec_match_len": consec_len,
                "consec_query_start": start_qi if consec_len >= MIN_CONSEC_LEN else -1,
                "consec_query_end": end_qi if consec_len >= MIN_CONSEC_LEN else -1,
                "consec_target_start": start_tj if consec_len >= MIN_CONSEC_LEN else -1,
                "consec_target_end": end_tj if consec_len >= MIN_CONSEC_LEN else -1,
                **pc_fields,
            })
        total_pairs_found += len(hit_indices)

        done += 1
        comparisons_done += targets_this_query

        # Flush to DB periodically
        if len(batch_buffer) >= batch_size:
            store.insert_similarities_batch(batch_buffer)
            batch_buffer.clear()

        # Progress reporting — based on comparisons, not query count,
        # so ETA reflects that later queries are progressively cheaper.
        if done % 10 == 0 or done == n:
            elapsed = time.time() - start_time
            if comparisons_done > 0:
                time_per_comp = elapsed / comparisons_done
                remaining_comps = total_comparisons - comparisons_done
                remaining_secs = remaining_comps * time_per_comp
            else:
                remaining_secs = 0
            eta = _format_eta(remaining_secs)
            pct = 100 * comparisons_done / total_comparisons if total_comparisons > 0 else 100

            filter_pct = ""
            if ra_filter is not None and comparisons_done > 0:
                filter_pct = (
                    f"  filtered: {100*total_filtered_out/comparisons_done:.0f}%"
                )

            print(
                f"  {done:>7,}/{n:,} queries  ({pct:5.1f}%)  "
                f"pairs found: {total_pairs_found:,}{filter_pct}  "
                f"ETA: {eta}",
                end="\r",
                flush=True,
            )

            if progress_cb:
                progress_cb(done, n, eta)

    # Final flush
    if batch_buffer:
        store.insert_similarities_batch(batch_buffer)

    elapsed_total = time.time() - start_time
    print()  # newline after \r progress
    filter_summary = ""
    if ra_filter is not None:
        filter_summary = f", {total_filtered_out:,} pairs filtered out"
    print(
        f"  Complete: {done:,} queries, {comparisons_done:,} comparisons, "
        f"{total_pairs_found:,} similar pairs found{filter_summary} "
        f"in {_format_eta(elapsed_total)}"
    )

    store.set_meta("db_size_residues", str(db_size))

    return {
        "total_pairs": total_pairs_found,
        "total_queries": done,
        "total_comparisons": comparisons_done,
        "total_filtered_out": total_filtered_out,
        "elapsed_seconds": elapsed_total,
    }


def _format_eta(seconds: float) -> str:
    if seconds < 60:
        return f"{seconds:.0f}s"
    elif seconds < 3600:
        return f"{seconds/60:.1f}min"
    else:
        return f"{seconds/3600:.1f}hr"
