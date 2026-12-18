"""Needleman-Wunsch: align both sequences end to end."""

from .scoring import Scoring, normalize
from .traceback import Alignment, traceback


def needleman_wunsch(a: str, b: str, scoring: Scoring = Scoring()) -> Alignment:
    a, b = normalize(a), normalize(b)
    m, n = len(a), len(b)
    matrix = [[0] * (n + 1) for _ in range(m + 1)]
    pointers = [[""] * (n + 1) for _ in range(m + 1)]
    for i in range(1, m + 1):
        matrix[i][0] = i * scoring.gap
        pointers[i][0] = "up"
    for j in range(1, n + 1):
        matrix[0][j] = j * scoring.gap
        pointers[0][j] = "left"
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            candidates = (
                (matrix[i-1][j-1] + scoring.substitution(a[i-1], b[j-1]), "diag"),
                (matrix[i-1][j] + scoring.gap, "up"),
                (matrix[i][j-1] + scoring.gap, "left"),
            )
            # max selects the first maximum: diagonal, up, left.
            matrix[i][j], pointers[i][j] = max(candidates, key=lambda pair: pair[0])
    return traceback("global", a, b, matrix, pointers, (m, n), scoring)
