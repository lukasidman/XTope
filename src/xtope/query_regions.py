"""Reconstruct and display local alignments for the hits selected by a query."""

from __future__ import annotations

from dataclasses import dataclass
from difflib import SequenceMatcher

from .aligner import GAP_EXTEND, GAP_OPEN, AlignmentResult
from .sw_fallback import BLOSUM62, LocalAlignment, sw_align
from .vectorized_sw import MIN_CONSEC_LEN


@dataclass(frozen=True)
class ExactRun:
    """One exact substring with zero-based starts on the two processed sequences."""

    query_start: int
    target_start: int
    sequence: str


@dataclass(frozen=True)
class HitRegions:
    """The best local alignment and independent longest exact run for one pair."""

    partner: str
    alignment: LocalAlignment | None
    run: ExactRun | None = None
    notice: str = ""

    @property
    def columns(self) -> str:
        """Display the actual number of aligned columns, including gaps."""
        return str(len(self.alignment.query_aligned)) if self.alignment else "—"


def _longest_run(query: str, target: str, reverse: bool = False) -> ExactRun | None:
    # Search the full pair. The longest exact run can lie outside the SW alignment.
    first, second = (target, query) if reverse else (query, target)
    i, j, size = SequenceMatcher(None, first, second, autojunk=False).find_longest_match()
    if size < MIN_CONSEC_LEN:
        return None
    if reverse:
        i, j = j, i
    return ExactRun(i, j, query[i : i + size])


def live_regions(hit: AlignmentResult) -> HitRegions:
    """Reuse the traceback already computed for the live query's length filter."""
    run = _longest_run(hit.query_seq.upper(), hit.target_seq.upper())
    return HitRegions(hit.target_id, hit.alignment, run)


def stored_regions(query_id: str, query: str | None, target: str | None, hit: dict) -> HitRegions:
    """Verify a stored hit against its sequences, keeping tie breaks in stored order."""
    partner = hit["partner_id"]
    if not hit["raw_score"]:
        return HitRegions(partner, None, notice="No positive sequence score recorded.")
    if not query or not target:
        return HitRegions(partner, None, notice="Processed sequence unavailable.")
    if (len(query), len(target)) != (hit["query_length"], hit["target_length"]):
        return HitRegions(partner, None, notice="Sequence lengths differ from the stored hit.")

    query, target = query.upper(), target.upper()
    reverse = hit["stored_query_id"] != query_id
    if reverse:
        alignment = sw_align(target, query, GAP_OPEN, GAP_EXTEND).swapped()
    else:
        alignment = sw_align(query, target, GAP_OPEN, GAP_EXTEND)
    if alignment.score != hit["raw_score"]:
        return HitRegions(partner, None, notice="Recomputed score differs from the stored hit.")

    run = _longest_run(query, target, reverse)
    notice = ""
    if (hit["consec_match_len"] or 0) >= MIN_CONSEC_LEN:
        size = hit["consec_match_len"]
        if not run or (
            len(run.sequence) != size
            or hit["consec_query_start"] != run.query_start
            or hit["consec_query_end"] != run.query_start + size - 1
            or hit["consec_target_start"] != run.target_start
            or hit["consec_target_end"] != run.target_start + size - 1
        ):
            notice = "Stored run differs from the recomputed match. Showing recomputed data."
    return HitRegions(partner, alignment, run, notice)


def _marker(a: str, b: str) -> str:
    if "-" in (a, b):
        return " "
    if a == b:
        return "|"
    return "+" if BLOSUM62.get((a, b), -4) > 0 else "."


def _alignment_lines(alignment: LocalAlignment, width: int) -> list[str]:
    q, t = alignment.query_aligned, alignment.target_aligned
    qi, ti = alignment.query_start, alignment.target_start
    digits = len(str(max(alignment.query_end, alignment.target_end)))
    lines = []
    for offset in range(0, len(q), width):
        a, b = q[offset : offset + width], t[offset : offset + width]
        qn, tn = len(a) - a.count("-"), len(b) - b.count("-")
        markers = "".join(_marker(x, y) for x, y in zip(a, b))
        lines.extend([
            f"    Query  {qi+1 if qn else '-':>{digits}}  {a}  {qi+qn if qn else '-'}",
            " " * (13 + digits) + markers,
            f"    Target {ti+1 if tn else '-':>{digits}}  {b}  {ti+tn if tn else '-'}",
        ])
        qi += qn
        ti += tn
    return lines


def format_regions(hits: list[HitRegions], width: int = 56) -> str:
    """Format the ranked pairs with one-based, inclusive coordinates on each row."""
    lines = [
        "\n  Matching regions (1-based, inclusive, after any tag removal)",
        "  | identical    + positive BLOSUM62    . other substitution    - gap",
    ]
    for rank, hit in enumerate(hits, 1):
        a = hit.alignment
        if a is None:
            lines.append(f"\n  #{rank}  {hit.partner}  —  Region unavailable. {hit.notice}")
            continue
        same = sum(x == y for x, y in zip(a.query_aligned, a.target_aligned))
        lines.append(
            f"\n  #{rank}  {hit.partner}    Query {a.query_start+1}–{a.query_end}"
            f"    Target {a.target_start+1}–{a.target_end}    {same}/{hit.columns} identical"
        )
        lines.extend(_alignment_lines(a, width))
        if hit.run:
            run = hit.run
            n = len(run.sequence)
            lines.append(
                f"    Longest exact run ({n} aa)    Query {run.query_start+1}–{run.query_start+n}"
                f"    Target {run.target_start+1}–{run.target_start+n}"
            )
            for offset in range(0, n, width):
                lines.append(f"      {run.sequence[offset : offset + width]}")
        else:
            lines.append(f"    No exact run of {MIN_CONSEC_LEN} or more residues.")
        if hit.notice:
            lines.append(f"    {hit.notice}")
    return "\n".join(lines)
