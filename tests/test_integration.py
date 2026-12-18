import csv
import io
from contextlib import redirect_stdout
from pathlib import Path
import tempfile
import unittest

from alignment_workbench import smith_waterman
from alignment_workbench.__main__ import main
from alignment_workbench.fasta import read_fasta
from alignment_workbench.scoring import SCHEMES
from alignment_workbench.study import ROOT, run_study
from data.generate import generate


class DataAndSuccessCriteria(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.output = Path(cls.temp.name) / "study.csv"
        cls.rows = run_study(ROOT / "data", cls.output)

    def find(self, pair, mode, scheme):
        return next(r for r in self.rows if (r["pair"], r["mode"], r["scheme"]) == (pair, mode, scheme))

    def test_partial_ranks_own_reference(self):
        for scheme in SCHEMES:
            scores = [self.find("partial_vs_" + ref, "global", scheme)["score"]
                      for ref in ("ref_a", "ref_b", "unrelated")]
            self.assertGreater(scores[0], max(scores[1:]))
            print(f"Global partial ranking ({scheme}): own={scores[0]}, other={scores[1]}, unrelated={scores[2]}", flush=True)

    def test_random_scores_lower_than_related(self):
        for scheme in SCHEMES:
            for mode in ("global", "local"):
                related = self.find("homolog_vs_ref_a", mode, scheme)["score"]
                control = self.find("random_vs_ref_a", mode, scheme)["score"]
                self.assertGreater(related, control)
                print(f"Related vs random ({scheme}, {mode}): {related} > {control}", flush=True)

    def test_local_non_negative(self):
        local = [r for r in self.rows if r["mode"] == "local"]
        self.assertTrue(all(r["score"] >= 0 for r in local))
        self.assertEqual(smith_waterman("A", "T").score, 0)
        print(f"Nonnegative local study scores: {len(local)}/{len(local)}; disjoint one-base score=0", flush=True)

    def test_reported_scores_equal_recomputed(self):
        for r in self.rows:
            self.assertEqual(r["score"], r["recomputed_score"])
            # Independently sum the emitted columns without trusting the reported statistics.
            a, b = r["aligned_a"], r["aligned_b"]
            independent = sum(r["gap"] if "-" in (x,y) else r["match"] if x == y else r["mismatch"]
                              for x,y in zip(a,b))
            self.assertEqual(r["score"], independent)
        print(f"Traceback score checks: {len(self.rows)}/{len(self.rows)} study alignments.", flush=True)

    def test_study_csv_and_parameter_effect(self):
        with self.output.open(newline="", encoding="utf-8") as handle:
            csv_rows = list(csv.DictReader(handle))
        self.assertEqual(len(csv_rows), 42)
        self.assertEqual(self.output.read_bytes(), (ROOT / "results/study.csv").read_bytes())
        self.assertNotEqual(self.find("book", "local", "default")["operations"],
                            self.find("book", "local", "strict_mismatch")["operations"])

    def test_dataset_reproducibility(self):
        expected, positions = generate()
        for filename, records in expected.items():
            self.assertEqual(read_fasta(ROOT / "data" / filename), records)
        refs, queries = expected["references.fasta"], expected["queries.fasta"]
        self.assertEqual(queries["partial_a"], refs["reference_a"][9:51])
        self.assertEqual(tuple(i for i,(a,b) in enumerate(zip(refs["reference_a"], queries["homolog_a"])) if a != b), positions)

    def test_fasta_validation(self):
        path = Path(self.temp.name) / "input.fa"
        for invalid in ("AC\n", ">a\n>a\nAC\n", ">a\nAC\n>a\nTT\n", ">a\nAX\n", ""):
            path.write_text(invalid)
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                read_fasta(path)
        path.write_text(">a description\nac\ngt\n>b\nN\n")
        self.assertEqual(read_fasta(path), {"a": "ACGT", "b": "N"})

    def test_cli_subcommands(self):
        out = io.StringIO()
        with redirect_stdout(out):
            main(["align", "AC", "A"])
            main(["fasta", str(ROOT/"data"/"hand_a.fasta"), str(ROOT/"data"/"hand_b.fasta")])
            main(["study", "--output", str(Path(self.temp.name)/"cli.csv")])
        self.assertIn("Score: 0; recomputed: 0", out.getvalue())
        self.assertIn("Pair: book_a vs book_b", out.getvalue())
        self.assertIn("Traceback scores verified: 42/42", out.getvalue())
