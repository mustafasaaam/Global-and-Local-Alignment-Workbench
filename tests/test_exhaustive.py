"""Independent oracle: enumerate complete paths, never use DP or traceback."""

from functools import lru_cache
from itertools import product
import unittest

from alignment_workbench import needleman_wunsch, smith_waterman
from alignment_workbench.scoring import SCHEMES


def all_alignments(a, b):
    """Yield every gapped pair; each step consumes A, B, or both."""
    if not a and not b:
        yield "", ""
        return
    if a and b:
        for x, y in all_alignments(a[1:], b[1:]):
            yield a[0] + x, b[0] + y
    if a:
        for x, y in all_alignments(a[1:], b):
            yield a[0] + x, "-" + y
    if b:
        for x, y in all_alignments(a, b[1:]):
            yield "-" + x, b[0] + y


def oracle_column_score(a, b, match, mismatch, gap):
    return sum(gap if x == "-" or y == "-" else match if x == y else mismatch
               for x, y in zip(a, b))


@lru_cache(maxsize=None)
def brute_global(a, b, match, mismatch, gap):
    return max(oracle_column_score(x, y, match, mismatch, gap)
               for x, y in all_alignments(a, b))


def brute_local(a, b, match, mismatch, gap):
    # A local alignment is a global alignment of some pair of substrings.
    # Include the empty choice; cached global enumeration only avoids repeats.
    return max(brute_global(a[i:j], b[k:l], match, mismatch, gap)
               for i in range(len(a)+1) for j in range(i, len(a)+1)
               for k in range(len(b)+1) for l in range(k, len(b)+1))


class ExhaustiveVerification(unittest.TestCase):
    def test_all_short_pairs_all_schemes_both_modes(self):
        sequences = ["".join(chars) for n in range(5) for chars in product("AC", repeat=n)]
        checks = 0
        for scoring in SCHEMES.values():
            params = (scoring.match, scoring.mismatch, scoring.gap)
            for a, b in product(sequences, repeat=2):
                for algorithm, oracle in ((needleman_wunsch, brute_global), (smith_waterman, brute_local)):
                    result = algorithm(a, b, scoring)
                    expected = oracle(a, b, *params)
                    self.assertEqual(result.score, expected, (result.mode, a, b, params))
                    self.assertEqual(result.score, oracle_column_score(result.aligned_a, result.aligned_b, *params))
                    self.assertEqual(result.aligned_a.replace("-", ""), a[result.start_a:result.end_a])
                    self.assertEqual(result.aligned_b.replace("-", ""), b[result.start_b:result.end_b])
                    if result.mode == "local":
                        self.assertGreaterEqual(result.score, 0)
                    else:
                        self.assertEqual((result.start_a, result.end_a, result.start_b, result.end_b),
                                         (0, len(a), 0, len(b)))
                    checks += 1
        print(f"Exhaustive verification: {len(sequences)} strings, {len(sequences)**2} ordered pairs, "
              f"{len(SCHEMES)} schemes, {checks} DP/oracle score comparisons.", flush=True)
