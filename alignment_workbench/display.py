"""Human-readable alignment, statistics and DP matrix output."""

from .scoring import MATRIX_LIMIT
from .traceback import Alignment


def format_matrix(result: Alignment) -> str:
    a, b, matrix = result.sequence_a, result.sequence_b, result.matrix
    if len(a) > MATRIX_LIMIT or len(b) > MATRIX_LIMIT:
        return (f"Matrix summary: {len(matrix)} rows x {len(matrix[0])} columns; "
                f"min={min(map(min, matrix))}; max={max(map(max, matrix))}; "
                f"bottom-right={matrix[-1][-1]}")
    width = max(3, max(len(str(value)) for row in matrix for value in row) + 1)
    rows = [" " * width + "".join(f"{c:>{width}}" for c in "-" + b)]
    for c, row in zip("-" + a, matrix):
        rows.append(f"{c:>{width}}" + "".join(f"{v:>{width}}" for v in row))
    return "DP matrix (rows=A, columns=B):\n" + "\n".join(rows)


def format_alignment(result: Alignment) -> str:
    s = result.stats
    scoring = result.scoring
    prefix_a = f"A [{result.start_a}, {result.end_a}): "
    prefix_b = f"B [{result.start_b}, {result.end_b}): "
    width = max(len(prefix_a), len(prefix_b))
    return "\n".join([
        f"Mode: {result.mode}",
        f"Scoring: match={scoring.match:+d}, mismatch={scoring.mismatch:+d}, gap={scoring.gap:+d}",
        prefix_a.ljust(width) + result.aligned_a,
        " " * width
        + "".join("|" if op == "M" else "." if op == "X" else " " for op in result.operations),
        prefix_b.ljust(width) + result.aligned_b,
        f"Operations: {result.operations}",
        f"Score: {result.score}; recomputed: {result.recomputed_score}",
        f"Matches: {s.matches}; mismatches: {s.mismatches}; gaps: {s.gaps}; "
        f"columns: {s.columns}; identity: {s.identity:.2f}%",
        format_matrix(result),
    ])
