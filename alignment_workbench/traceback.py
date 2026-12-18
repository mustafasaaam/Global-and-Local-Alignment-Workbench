"""Traceback, aligned-string rescoring and alignment statistics."""

from dataclasses import dataclass
from .scoring import Scoring


@dataclass(frozen=True)
class Statistics:
    matches: int
    mismatches: int
    gaps: int

    @property
    def columns(self) -> int:
        return self.matches + self.mismatches + self.gaps

    @property
    def identity(self) -> float:
        return 100 * self.matches / self.columns if self.columns else 0.0


def operations(a: str, b: str) -> str:
    """M=match, X=mismatch, D=base in a/gap in b, I=gap in a/base in b."""
    if len(a) != len(b):
        raise ValueError("aligned strings must have equal lengths")
    result = []
    for x, y in zip(a, b):
        if x == y == "-":
            raise ValueError("double-gap column")
        result.append("I" if x == "-" else "D" if y == "-" else "M" if x == y else "X")
    return "".join(result)


def statistics(a: str, b: str) -> Statistics:
    ops = operations(a, b)
    return Statistics(ops.count("M"), ops.count("X"), ops.count("D") + ops.count("I"))


def recompute_score(a: str, b: str, scoring: Scoring) -> int:
    """Score the actual emitted columns, without using the DP matrix."""
    ops = operations(a, b)
    return (ops.count("M") * scoring.match + ops.count("X") * scoring.mismatch
            + (ops.count("D") + ops.count("I")) * scoring.gap)


@dataclass
class Alignment:
    mode: str
    sequence_a: str
    sequence_b: str
    aligned_a: str
    aligned_b: str
    score: int
    start_a: int
    end_a: int
    start_b: int
    end_b: int
    scoring: Scoring
    matrix: list[list[int]]

    @property
    def operations(self) -> str:
        return operations(self.aligned_a, self.aligned_b)

    @property
    def stats(self) -> Statistics:
        return statistics(self.aligned_a, self.aligned_b)

    @property
    def recomputed_score(self) -> int:
        return recompute_score(self.aligned_a, self.aligned_b, self.scoring)


def traceback(mode: str, a: str, b: str, matrix: list[list[int]],
              pointers: list[list[str]], end: tuple[int, int],
              scoring: Scoring) -> Alignment:
    i, j = end
    left, right = [], []
    while pointers[i][j]:
        direction = pointers[i][j]
        if direction == "diag":
            i -= 1
            j -= 1
            left.append(a[i])
            right.append(b[j])
        elif direction == "up":
            i -= 1
            left.append(a[i])
            right.append("-")
        elif direction == "left":
            j -= 1
            left.append("-")
            right.append(b[j])
        else:
            raise RuntimeError("invalid traceback pointer")
    result = Alignment(mode, a, b, "".join(reversed(left)), "".join(reversed(right)),
                       matrix[end[0]][end[1]], i, end[0], j, end[1], scoring, matrix)
    # These runtime checks remain active even with Python's -O flag.
    if (result.recomputed_score != result.score
            or result.aligned_a.replace("-", "") != a[i:end[0]]
            or result.aligned_b.replace("-", "") != b[j:end[1]]):
        raise RuntimeError("traceback is inconsistent with matrix or coordinates")
    return result
