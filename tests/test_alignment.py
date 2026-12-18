import unittest
from alignment_workbench import Scoring, needleman_wunsch, smith_waterman
from alignment_workbench.display import format_matrix
from alignment_workbench.traceback import recompute_score, operations


class KnownAnswers(unittest.TestCase):
    def test_tiny_hand_calculation(self):
        result = needleman_wunsch("AC", "A")
        self.assertEqual(result.matrix, [[0, -2], [-2, 2], [-4, 0]])
        self.assertEqual((result.aligned_a, result.aligned_b, result.score, result.operations),
                         ("AC", "A-", 0, "MD"))
        self.assertEqual((result.stats.matches, result.stats.mismatches, result.stats.gaps,
                          result.stats.identity), (1, 0, 1, 50.0))
        self.assertEqual((result.start_a, result.end_a, result.start_b, result.end_b), (0, 2, 0, 1))
        self.assertEqual(result.recomputed_score, 0)

    def test_book_pair(self):
        result = needleman_wunsch("AATCTATA", "AAGATA")
        self.assertEqual((result.aligned_a, result.aligned_b, result.operations, result.score),
                         ("AATCTATA", "AA--GATA", "MMDDXMMM", 5))
        local = smith_waterman("AATCTATA", "AAGATA")
        self.assertEqual(local.score, 6)
        self.assertEqual(local.recomputed_score, 6)

    def test_local_known_region(self):
        result = smith_waterman("TTACGG", "AC")
        self.assertEqual((result.aligned_a, result.aligned_b, result.score, result.operations),
                         ("AC", "AC", 4, "MM"))
        self.assertEqual((result.start_a, result.end_a, result.start_b, result.end_b), (2, 4, 0, 2))

    def test_empty_and_negative_local(self):
        for a, b in [("", ""), ("AC", ""), ("", "AC"), ("AAA", "TTT")]:
            with self.subTest(a=a, b=b):
                local = smith_waterman(a, b)
                self.assertEqual((local.score, local.aligned_a, local.aligned_b), (0, "", ""))
                self.assertEqual(local.stats.identity, 0.0)
        self.assertEqual(needleman_wunsch("", "AC").operations, "II")
        self.assertEqual(needleman_wunsch("AC", "").score, -4)

    def test_ties(self):
        # Mismatch equals the cost of two gaps: diagonal wins.
        self.assertEqual(needleman_wunsch("A", "C", Scoring(2, -4, -2)).operations, "X")
        # Up and left tie above diagonal: up wins, yielding I then D.
        self.assertEqual(needleman_wunsch("A", "C", Scoring(2, -5, -2)).operations, "ID")
        self.assertEqual(smith_waterman("ACA", "A").start_a, 0)

    def test_validation_and_n(self):
        self.assertEqual(needleman_wunsch("n", "A").score, -1)
        self.assertEqual(needleman_wunsch("n", "N").score, 2)
        with self.assertRaises(ValueError):
            needleman_wunsch("AU", "A")
        with self.assertRaises(ValueError):
            Scoring(2, -1, 1)
        with self.assertRaises(ValueError):
            operations("--", "--")
        with self.assertRaises(ValueError):
            recompute_score("A", "AA", Scoring())

    def test_matrix_display_boundary(self):
        self.assertTrue(format_matrix(needleman_wunsch("A"*20, "C"*20)).startswith("DP matrix"))
        self.assertTrue(format_matrix(needleman_wunsch("A"*21, "C"*20)).startswith("Matrix summary"))
        self.assertTrue(format_matrix(smith_waterman("A"*20, "C"*21)).startswith("Matrix summary"))
