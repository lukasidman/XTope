"""Smith-Waterman scoring and traceback with affine gap penalties."""

from dataclasses import dataclass

import numpy as np

# BLOSUM62 as a flat dict (subset of commonly needed pairs)
# Full matrix loaded from data below
_BLOSUM62_RAW = """
   A  R  N  D  C  Q  E  G  H  I  L  K  M  F  P  S  T  W  Y  V
A  4 -1 -2 -2  0 -1 -1  0 -2 -1 -1 -1 -1 -2 -1  1  0 -3 -2  0
R -1  5  0 -2 -3  1  0 -2  0 -3 -2  2 -1 -3 -2 -1 -1 -3 -2 -3
N -2  0  6  1 -3  0  0  0  1 -3 -3  0 -2 -3 -2  1  0 -4 -2 -3
D -2 -2  1  6 -3  0  2 -1 -1 -3 -4 -1 -3 -3 -1  0 -1 -4 -3 -3
C  0 -3 -3 -3  9 -3 -4 -3 -3 -1 -1 -3 -1 -2 -3 -1 -1 -2 -2 -1
Q -1  1  0  0 -3  5  2 -2  0 -3 -2  1  0 -3 -1  0 -1 -2 -1 -2
E -1  0  0  2 -4  2  5 -2  0 -3 -3  1 -2 -3 -1  0 -1 -3 -2 -2
G  0 -2  0 -1 -3 -2 -2  6 -2 -4 -4 -2 -3 -3 -2  0 -2 -2 -3 -3
H -2  0  1 -1 -3  0  0 -2  8 -3 -3 -1 -2 -1 -2 -1 -2 -2  2 -3
I -1 -3 -3 -3 -1 -3 -3 -4 -3  4  2 -3  1  0 -3 -2 -1 -3 -1  3
L -1 -2 -3 -4 -1 -2 -3 -4 -3  2  4 -2  2  0 -3 -2 -1 -2 -1  1
K -1  2  0 -1 -3  1  1 -2 -1 -3 -2  5 -1 -3 -1  0 -1 -3 -2 -2
M -1 -1 -2 -3 -1  0 -2 -3 -2  1  2 -1  5  0 -2 -1 -1 -1 -1  1
F -2 -3 -3 -3 -2 -3 -3 -3 -1  0  0 -3  0  6 -4 -2 -2  1  3 -1
P -1 -2 -2 -1 -3 -1 -1 -2 -2 -3 -3 -1 -2 -4  7 -1 -1 -4 -3 -2
S  1 -1  1  0 -1  0  0  0 -1 -2 -2  0 -1 -2 -1  4  1 -3 -2 -2
T  0 -1  0 -1 -1 -1 -1 -2 -2 -1 -1 -1 -1 -2 -1  1  5 -2 -2  0
W -3 -3 -4 -4 -2 -2 -3 -2 -2 -3 -2 -3 -1  1 -4 -3 -2 11  2 -3
Y -2 -2 -2 -3 -2 -1 -2 -3  2 -1 -1 -2 -1  3 -3 -2 -2  2  7 -1
V  0 -3 -3 -3 -1 -2 -2 -3 -3  3  1 -2  1 -1 -2 -2  0 -3 -1  4
"""

def _parse_blosum62() -> dict[tuple[str, str], int]:
    lines = [line for line in _BLOSUM62_RAW.strip().splitlines() if line.strip()]
    headers = lines[0].split()
    matrix = {}
    for line in lines[1:]:
        parts = line.split()
        aa1 = parts[0]
        for j, aa2 in enumerate(headers):
            matrix[(aa1, aa2)] = int(parts[j+1])
    return matrix

BLOSUM62 = _parse_blosum62()


@dataclass(frozen=True)
class LocalAlignment:
    """Gapped rows and their zero-based, half-open slices in the two input sequences."""

    score: int
    query_start: int
    query_end: int
    target_start: int
    target_end: int
    query_aligned: str
    target_aligned: str

    def swapped(self) -> "LocalAlignment":
        """Exchange the two rows without choosing another tied optimum."""
        return LocalAlignment(
            self.score, self.target_start, self.target_end, self.query_start, self.query_end,
            self.target_aligned, self.query_aligned,
        )


def _score_matrices(
    seq1: str, seq2: str, gap_open: int, gap_extend: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int, int]:
    """Return scores and the first maximizing cell in row-major order."""
    m, n = len(seq1), len(seq2)

    # E advances along seq2 (gap in seq1), F along seq1 (gap in seq2).
    NEG_INF = -10**6
    H = np.zeros((m+1, n+1), dtype=np.int32)
    E = np.full((m+1, n+1), NEG_INF, dtype=np.int32)
    F = np.full((m+1, n+1), NEG_INF, dtype=np.int32)

    best_score = 0
    best_i = 0
    best_j = 0

    for i in range(1, m+1):
        for j in range(1, n+1):
            aa1 = seq1[i-1]
            aa2 = seq2[j-1]
            sub = BLOSUM62.get((aa1, aa2), -4)

            E[i, j] = max(E[i, j-1] - gap_extend, H[i, j-1] - gap_open)
            F[i, j] = max(F[i-1, j] - gap_extend, H[i-1, j] - gap_open)
            H[i, j] = max(0, H[i-1, j-1] + sub, E[i, j], F[i, j])

            if H[i, j] > best_score:
                best_score = int(H[i, j])
                best_i = i
                best_j = j

    return H, E, F, best_i, best_j


def sw_score(seq1: str, seq2: str, gap_open: int = 10, gap_extend: int = 1) -> tuple[int, int]:
    """Return the raw score and exclusive end in seq2, as used for tag removal."""
    h, _, _, i, j = _score_matrices(seq1, seq2, gap_open, gap_extend)
    return int(h[i, j]), j


def sw_align(query: str, target: str, gap_open: int = 10, gap_extend: int = 1) -> LocalAlignment:
    """Trace one optimal local alignment, following gap states until each gap opens."""
    query, target = query.upper(), target.upper()
    h, e, f, end_i, end_j = _score_matrices(query, target, gap_open, gap_extend)
    i, j = end_i, end_j
    q_row: list[str] = []
    t_row: list[str] = []
    state = "match"
    while state != "match" or h[i, j] > 0:
        if state == "match":
            sub = BLOSUM62.get((query[i-1], target[j-1]), -4)
            if h[i, j] == h[i-1, j-1] + sub:
                q_row.append(query[i-1])
                t_row.append(target[j-1])
                i -= 1
                j -= 1
                continue
            state = "horizontal" if h[i, j] == e[i, j] else "vertical"

        if state == "horizontal":
            if e[i, j] == h[i, j-1] - gap_open:
                state = "match"
            q_row.append("-")
            t_row.append(target[j-1])
            j -= 1
        else:
            if f[i, j] == h[i-1, j] - gap_open:
                state = "match"
            q_row.append(query[i-1])
            t_row.append("-")
            i -= 1

    return LocalAlignment(
        int(h[end_i, end_j]), i, end_i, j, end_j,
        "".join(reversed(q_row)), "".join(reversed(t_row)),
    )
