"""Linear score parameters and DNA validation."""

from dataclasses import dataclass

DNA = frozenset("ACGTN")
MATRIX_LIMIT = 20


@dataclass(frozen=True)
class Scoring:
    match: int = 2
    mismatch: int = -1
    gap: int = -2

    def __post_init__(self):
        if any(type(v) is not int for v in (self.match, self.mismatch, self.gap)):
            raise ValueError("scores must be integers")
        if self.match <= 0 or self.mismatch > 0 or self.gap > 0:
            raise ValueError("match must be positive; mismatch and gap must be non-positive")

    def substitution(self, a: str, b: str) -> int:
        return self.match if a == b else self.mismatch


SCHEMES = {
    "default": Scoring(2, -1, -2),
    "strict_mismatch": Scoring(2, -4, -2),
    "strict_gap": Scoring(2, -1, -5),
}


def normalize(sequence: str) -> str:
    sequence = sequence.upper()
    invalid = sorted(set(sequence) - DNA)
    if invalid:
        raise ValueError(f"invalid DNA symbol(s): {', '.join(invalid)}")
    return sequence
