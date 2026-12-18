"""Run with python -m alignment_workbench."""

import argparse
from pathlib import Path
from .display import format_alignment
from .fasta import read_fasta
from .scoring import Scoring
from .study import ALGORITHMS, ROOT, run_study


def add_scoring(parser):
    parser.add_argument("--mode", choices=ALGORITHMS, default="global")
    parser.add_argument("--match", type=int, default=2)
    parser.add_argument("--mismatch", type=int, default=-1)
    parser.add_argument("--gap", type=int, default=-2)


def main(argv=None):
    parser = argparse.ArgumentParser(description="Global and Local Alignment Workbench")
    sub = parser.add_subparsers(dest="command", required=True)
    pair = sub.add_parser("align", help="align two DNA strings")
    pair.add_argument("a")
    pair.add_argument("b")
    add_scoring(pair)
    fasta = sub.add_parser("fasta", help="align every A FASTA record against every B record")
    fasta.add_argument("a", type=Path)
    fasta.add_argument("b", type=Path)
    add_scoring(fasta)
    study = sub.add_parser("study", help="write the three-scheme experiment CSV")
    study.add_argument("--data-dir", type=Path, default=ROOT / "data")
    study.add_argument("--output", type=Path, default=Path("results/study.csv"))
    args = parser.parse_args(argv)
    try:
        if args.command == "study":
            rows = run_study(args.data_dir, args.output)
            print(f"Study: {len(rows)} alignments; {len(set(r['pair'] for r in rows))} pairs; "
                  f"{len(set(r['scheme'] for r in rows))} schemes; "
                  f"{len(set(r['mode'] for r in rows))} modes")
            print(f"Traceback scores verified: {sum(r['score'] == r['recomputed_score'] for r in rows)}/{len(rows)}")
            print(f"CSV: {args.output.as_posix()}")
        else:
            scoring = Scoring(args.match, args.mismatch, args.gap)
            align = ALGORITHMS[args.mode]
            if args.command == "align":
                print(format_alignment(align(args.a, args.b, scoring)))
            else:
                records_a, records_b = read_fasta(args.a), read_fasta(args.b)
                for id_a, a in records_a.items():
                    for id_b, b in records_b.items():
                        print(f"Pair: {id_a} vs {id_b}")
                        print(format_alignment(align(a, b, scoring)))
                        print()
    except (ValueError, OSError, KeyError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
