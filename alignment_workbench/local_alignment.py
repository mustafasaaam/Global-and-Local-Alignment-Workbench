"""Smith-Waterman: find the highest-scoring pair of subsequences."""

from .scoring import Scoring, normalize
from .traceback import Alignment, traceback


def smith_waterman(a: str, b: str, scoring: Scoring = Scoring()) -> Alignment:
    a, b = normalize(a), normalize(b)
    m, n = len(a), len(b)
    matrix = [[0] * (n + 1) for _ in range(m + 1)]
    pointers = [[""] * (n + 1) for _ in range(m + 1)]
    best = 0
    end = (0, 0)
    for i in range(1, m + 1):
        for j in range(1, n + 1):
            candidates = (
                (matrix[i-1][j-1] + scoring.substitution(a[i-1], b[j-1]), "diag"),
                (matrix[i-1][j] + scoring.gap, "up"),
                (matrix[i][j-1] + scoring.gap, "left"),
            )
            score, direction = max(candidates, key=lambda pair: pair[0])
            if score > 0:
                matrix[i][j], pointers[i][j] = score, direction
            # Strict > keeps the first maximum in row-major order.
            if matrix[i][j] > best:
                best, end = matrix[i][j], (i, j)
    return traceback("local", a, b, matrix, pointers, end, scoring)
