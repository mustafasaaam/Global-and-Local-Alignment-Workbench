"""Run each of the specified linear schemes on the same reproducible pairs."""

import csv
from pathlib import Path
from .fasta import read_fasta
from .global_alignment import needleman_wunsch
from .local_alignment import smith_waterman
from .scoring import SCHEMES

ALGORITHMS = {"global": needleman_wunsch, "local": smith_waterman}
ROOT = Path(__file__).resolve().parent.parent


def study_pairs(data_dir: Path):
    refs = read_fasta(data_dir / "references.fasta")
    queries = read_fasta(data_dir / "queries.fasta")
    hand_a = read_fasta(data_dir / "hand_a.fasta")
    hand_b = read_fasta(data_dir / "hand_b.fasta")
    return [
        ("tiny", hand_a["tiny_a"], hand_b["tiny_b"]),
        ("book", hand_a["book_a"], hand_b["book_b"]),
        ("partial_vs_ref_a", queries["partial_a"], refs["reference_a"]),
        ("partial_vs_ref_b", queries["partial_a"], refs["reference_b"]),
        ("partial_vs_unrelated", queries["partial_a"], refs["unrelated"]),
        ("homolog_vs_ref_a", queries["homolog_a"], refs["reference_a"]),
        ("random_vs_ref_a", queries["random_control"], refs["reference_a"]),
    ]


def run_study(data_dir: Path, output: Path) -> list[dict]:
    rows = []
    for name, a, b in study_pairs(data_dir):
        for scheme, scoring in SCHEMES.items():
            for mode, algorithm in ALGORITHMS.items():
                result = algorithm(a, b, scoring)
                stats = result.stats
                rows.append({
                    "pair": name, "scheme": scheme, "mode": mode,
                    "match": scoring.match, "mismatch": scoring.mismatch, "gap": scoring.gap,
                    "score": result.score, "recomputed_score": result.recomputed_score,
                    "matches": stats.matches, "mismatches": stats.mismatches,
                    "gaps": stats.gaps, "columns": stats.columns,
                    "identity_percent": f"{stats.identity:.2f}",
                    "start_a": result.start_a, "end_a": result.end_a,
                    "start_b": result.start_b, "end_b": result.end_b,
                    "operations": result.operations,
                    "aligned_a": result.aligned_a, "aligned_b": result.aligned_b,
                })
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return rows
