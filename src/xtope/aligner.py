"""
Smith-Waterman alignment scoring module.
Uses a pure-Python implementation for per-pair alignment and traceback.
For bulk scoring, use the batched NumPy/CuPy approach in the pipeline.
"""

from dataclasses import dataclass

from .evalue import (
    compute_bit_score,
    compute_evalue,
    get_karlin_altschul_params,
)
from .sw_fallback import LocalAlignment, sw_align, sw_score

GAP_OPEN   = 10
GAP_EXTEND = 1

DEFAULT_MATRIX = "blosum62"


@dataclass
class AlignmentResult:
    query_id:           str
    target_id:          str
    raw_score:          int
    bit_score:          float
    evalue:             float
    query_length:       int
    target_length:      int
    aligned_region_len: int
    query_seq:          str
    target_seq:         str
    alignment:          LocalAlignment | None = None

    def to_dict(self) -> dict:
        return {
            "query_id":           self.query_id,
            "target_id":          self.target_id,
            "raw_score":          self.raw_score,
            "bit_score":          round(self.bit_score, 1),
            "evalue":             self.evalue,
            "query_length":       self.query_length,
            "target_length":      self.target_length,
            "aligned_region_len": self.aligned_region_len,
            "query_seq":          self.query_seq,
            "target_seq":         self.target_seq,
        }


def align_pair(
    query_seq:   str,
    target_seq:  str,
    query_id:    str = "query",
    target_id:   str = "target",
    matrix_name: str = DEFAULT_MATRIX,
    db_size:     int = 1_000_000,
) -> AlignmentResult:
    """Align two sequences and compute E-value and bit-score.

    Args:
        query_seq: Query amino acid sequence.
        target_seq: Target amino acid sequence.
        query_id: Identifier for the query.
        target_id: Identifier for the target.
        matrix_name: Substitution matrix name.
        db_size: Total database size in residues (for E-value computation).

    Returns:
        AlignmentResult with raw score, bit-score, and E-value.
    """
    lambda_, K, H = get_karlin_altschul_params(GAP_OPEN, GAP_EXTEND, matrix_name)
    alignment = sw_align(query_seq, target_seq, GAP_OPEN, GAP_EXTEND)
    score = alignment.score

    bit = compute_bit_score(score, lambda_, K)
    evalue = compute_evalue(score, len(query_seq), db_size, lambda_, K, H)

    return AlignmentResult(
        query_id=query_id, target_id=target_id,
        raw_score=score, bit_score=bit, evalue=evalue,
        query_length=len(query_seq), target_length=len(target_seq),
        aligned_region_len=len(alignment.query_aligned),
        query_seq=query_seq, target_seq=target_seq,
        alignment=alignment,
    )


def batch_align(
    query_seq:       str,
    query_id:        str,
    candidates:      list,
    matrix_name:     str   = DEFAULT_MATRIX,
    max_evalue:      float = 0.01,
    min_aligned_len: int   = 8,
    db_size:         int   = 1_000_000,
    top_n:           int | None = None,
) -> list[AlignmentResult]:
    """Align a query against multiple candidates, filtering by E-value.

    Args:
        query_seq: Query amino acid sequence.
        query_id: Identifier for the query.
        candidates: List of (target_id, target_seq) tuples.
        matrix_name: Substitution matrix name.
        max_evalue: Maximum E-value to keep a result (lower = stricter).
        min_aligned_len: Minimum number of alignment columns, including gaps.
        db_size: Total database size in residues (for E-value computation).
        top_n: Stop tracing hits after this many pass the length filter.

    Returns:
        List of AlignmentResult, sorted by E-value ascending (best first).
    """
    lambda_, K, H = get_karlin_altschul_params(GAP_OPEN, GAP_EXTEND, matrix_name)

    ranked = []
    query = query_seq.upper()
    for target_id, target_seq in candidates:
        score, _ = sw_score(query, target_seq.upper(), GAP_OPEN, GAP_EXTEND)
        evalue = compute_evalue(score, len(query_seq), db_size, lambda_, K, H)
        if score > 0 and evalue <= max_evalue:
            ranked.append((evalue, target_id, target_seq))

    # The target endpoint returned by sw_score includes any unaligned prefix.
    # Trace candidates in rank order to apply the actual length cutoff before top_n.
    results: list[AlignmentResult] = []
    ranked.sort(key=lambda row: row[0])
    for _, target_id, target_seq in ranked:
        if top_n is not None and len(results) >= top_n:
            break
        hit = align_pair(query_seq, target_seq, query_id, target_id, matrix_name, db_size)
        if hit.aligned_region_len >= min_aligned_len:
            results.append(hit)
    return results
