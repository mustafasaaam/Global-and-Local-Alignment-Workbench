# Global and Local Alignment Workbench

University **Introduction to Bioinformatics — Project 9**, Lab 7 alignment exercise.

A dependency-free Python 3.10+ workbench for pairwise DNA alignment. It implements
Needleman–Wunsch (global) and Smith–Waterman (local) directly with dynamic
programming and traceback. The CLI reports aligned strings, operations,
coordinates, scores, identity and a matrix or matrix summary. The parameter
study compares the specified linear scoring schemes and writes a reproducible CSV.

Only global and local DNA alignment with linear gap penalties are in scope.

## Run from a clean folder

Open a terminal in the extracted project directory. No installation, virtual
environment or external data download is needed. All commands use the standard
library. On Windows, replace `python` with `py` if necessary.

### Generate the bundled synthetic FASTA data

The generator uses a private seeded random number generator, a uniform DNA
alphabet and controlled substitutions. Its output is committed, so generation
is optional. The following command regenerates the same files.

```bash
python data/generate.py
```

Actual output:

```text
Seed: 42
Homolog substitution positions (zero-based): 3, 10, 17, 24, 31, 38, 45, 52
Partial reference interval: [9, 51)
references.fasta: reference_a=60 bases, reference_b=60 bases, unrelated=60 bases
queries.fasta: partial_a=42 bases, homolog_a=60 bases, random_control=60 bases
hand_a.fasta: tiny_a=2 bases, book_a=8 bases
hand_b.fasta: tiny_b=1 bases, book_b=6 bases
```

`reference_a`, `reference_b` and `unrelated` are independent synthetic
reference strings. `partial_a` is copied directly from the recorded interval
of `reference_a`. `homolog_a` is a constructed related sequence with substitutions
at the recorded positions. `random_control` is generated independently.
These are educational gene-like strings, not actual genes, experimentally
verified homologs, or real biological sequences. There are no accession numbers.
The hand FASTA files contain a minimal invented pair and the short example pair
from the course book. No network access is necessary.

Data source: `data/generate.py` (synthetic generator and explicitly labelled
hand examples). The book example is the pair AATCTATA / AAGATA from
*Introduction to Bioinformatics*, Dr. Mohamed Issa and Dr. Ibrahim Zaghloul,
section 3.2.3, “Alignment Procedure and Scoring”. The recurrence and traceback
approach follow the book's sequence-alignment and dynamic-programming sections
3.2 and 5.2.3–5.2.6. The scope follows the supplied *Introduction to
Bioinformatics Team Project Portfolio*, Project 9. The source course files
are not redistributed.

### Align a pair: global

Use the `align` subcommand with both DNA strings. Global alignment is the default.
This is also the hand-worked known-answer test.

```bash
python -m alignment_workbench align AC A
```

Actual output:

```text
Mode: global
Scoring: match=+2, mismatch=-1, gap=-2
A [0, 2): AC
          | 
B [0, 1): A-
Operations: MD
Score: 0; recomputed: 0
Matches: 1; mismatches: 0; gaps: 1; columns: 2; identity: 50.00%
DP matrix (rows=A, columns=B):
     -  A
  -  0 -2
  A -2  2
  C -4  0
```

Hand calculation: initialize the empty-prefix cell to zero; each boundary cell
accumulates the gap penalty. The A/A cell takes the diagonal match (+2).
The final C/A cell compares diagonal (-3), up (0) and left (-6).
Up is best: C aligns with a gap, giving AC / A- and total
`2 + (-2) = 0`. One match across two columns is 50% identity.
The unit test checks the complete hand matrix, alignment, operations, coordinates
and score.

### Align a pair: local with custom scoring

Use `--mode local` and optionally override the match, mismatch and gap values.
The following is the course book pair under the strict-mismatch scheme.

```bash
python -m alignment_workbench align AATCTATA AAGATA --mode local --mismatch -4
```

Actual output:

```text
Mode: local
Scoring: match=+2, mismatch=-4, gap=-2
A [5, 8): ATA
          |||
B [3, 6): ATA
Operations: MMM
Score: 6; recomputed: 6
Matches: 3; mismatches: 0; gaps: 0; columns: 3; identity: 100.00%
DP matrix (rows=A, columns=B):
     -  A  A  G  A  T  A
  -  0  0  0  0  0  0  0
  A  0  2  2  0  2  0  2
  A  0  2  4  2  2  0  2
  T  0  0  2  0  0  4  2
  C  0  0  0  0  0  2  0
  T  0  0  0  0  0  2  0
  A  0  2  2  0  2  0  4
  T  0  0  0  0  0  4  2
  A  0  2  2  0  2  2  6
```

For the same book pair, run global alignment with the default scheme:

```bash
python -m alignment_workbench align AATCTATA AAGATA --mode global
```

Actual output:

```text
Mode: global
Scoring: match=+2, mismatch=-1, gap=-2
A [0, 8): AATCTATA
          ||  .|||
B [0, 6): AA--GATA
Operations: MMDDXMMM
Score: 5; recomputed: 5
Matches: 5; mismatches: 1; gaps: 2; columns: 8; identity: 62.50%
DP matrix (rows=A, columns=B):
       -   A   A   G   A   T   A
   -   0  -2  -4  -6  -8 -10 -12
   A  -2   2   0  -2  -4  -6  -8
   A  -4   0   4   2   0  -2  -4
   T  -6  -2   2   3   1   2   0
   C  -8  -4   0   1   2   0   1
   T -10  -6  -2  -1   0   4   2
   A -12  -8  -4  -3   1   2   6
   T -14 -10  -6  -5  -1   3   4
   A -16 -12  -8  -7  -3   1   5
```

The global book alignment achieves five matches, one mismatch and two gap
columns, giving `5*2 + 1*(-1) + 2*(-2) = 5`. The G in the second sequence
has no matching residue in the first, so at most five residues can match.
Aligning both sequences requires at least two gap columns; extra pairs of
gaps cannot raise the score above the observed solution. This independently
explains why the expected score is optimal under the default scheme.

### Align records from FASTA files

The `fasta` command aligns every record in the first file against every record
in the second. It accepts the same scoring options as `align`. The bundled hand
files demonstrate multi-record input:

```bash
python -m alignment_workbench fasta data/hand_a.fasta data/hand_b.fasta --mode global
```

Actual output:

```text
Pair: tiny_a vs tiny_b
Mode: global
Scoring: match=+2, mismatch=-1, gap=-2
A [0, 2): AC
          | 
B [0, 1): A-
Operations: MD
Score: 0; recomputed: 0
Matches: 1; mismatches: 0; gaps: 1; columns: 2; identity: 50.00%
DP matrix (rows=A, columns=B):
     -  A
  -  0 -2
  A -2  2
  C -4  0

Pair: tiny_a vs book_b
Mode: global
Scoring: match=+2, mismatch=-1, gap=-2
A [0, 2): ---A-C
             | .
B [0, 6): AAGATA
Operations: IIIMIX
Score: -7; recomputed: -7
Matches: 1; mismatches: 1; gaps: 4; columns: 6; identity: 16.67%
DP matrix (rows=A, columns=B):
       -   A   A   G   A   T   A
   -   0  -2  -4  -6  -8 -10 -12
   A  -2   2   0  -2  -4  -6  -8
   C  -4   0   1  -1  -3  -5  -7

Pair: book_a vs tiny_b
Mode: global
Scoring: match=+2, mismatch=-1, gap=-2
A [0, 8): AATCTATA
                 |
B [0, 1): -------A
Operations: DDDDDDDM
Score: -12; recomputed: -12
Matches: 1; mismatches: 0; gaps: 7; columns: 8; identity: 12.50%
DP matrix (rows=A, columns=B):
       -   A
   -   0  -2
   A  -2   2
   A  -4   0
   T  -6  -2
   C  -8  -4
   T -10  -6
   A -12  -8
   T -14 -10
   A -16 -12

Pair: book_a vs book_b
Mode: global
Scoring: match=+2, mismatch=-1, gap=-2
A [0, 8): AATCTATA
          ||  .|||
B [0, 6): AA--GATA
Operations: MMDDXMMM
Score: 5; recomputed: 5
Matches: 5; mismatches: 1; gaps: 2; columns: 8; identity: 62.50%
DP matrix (rows=A, columns=B):
       -   A   A   G   A   T   A
   -   0  -2  -4  -6  -8 -10 -12
   A  -2   2   0  -2  -4  -6  -8
   A  -4   0   4   2   0  -2  -4
   T  -6  -2   2   3   1   2   0
   C  -8  -4   0   1   2   0   1
   T -10  -6  -2  -1   0   4   2
   A -12  -8  -4  -3   1   2   6
   T -14 -10  -6  -5  -1   3   4
   A -16 -12  -8  -7  -3   1   5
```

For the full synthetic collection, run:

```bash
python -m alignment_workbench fasta data/queries.fasta data/references.fasta --mode global
```

A real excerpt from that command (first pair's matrix summary and score):

```text
Pair: partial_a vs reference_a
Mode: global
Scoring: match=+2, mismatch=-1, gap=-2
A [0, 42): ---------AAGAAGGAGTATGCATCAATGTGGTCGTGTGGAACAAACG---C------C
                    ||||||||||||||||||||||||||||||||||||||||   |      |
B [0, 60): GACAGGTACAAGAAGGAGTATGCATCAATGTGGTCGTGTGGAACAAACGCCACTGGAGAC
Operations: IIIIIIIIIMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMMIIIMIIIIIIM
Score: 48; recomputed: 48
Matches: 42; mismatches: 0; gaps: 18; columns: 60; identity: 70.00%
Matrix summary: 43 rows x 61 columns; min=-120; max=66; bottom-right=48
```

### Run the parameter study

The `study` command writes a CSV with the score, recomputed score, match/mismatch/gap
counts, identity, coordinates, operations and aligned strings. Use `--data-dir`
to select a directory containing the expected FASTA file names and
`--output` to change the output path.

```bash
python -m alignment_workbench study --output results/study.csv
```

Actual output:

```text
Study: 42 alignments; 7 pairs; 3 schemes; 2 modes
Traceback scores verified: 42/42
CSV: results/study.csv
```

## Algorithms and output conventions

Let F[i,j] be the score for prefixes of A and B, and let s(a,b) be the match
or mismatch score. Needleman–Wunsch initializes F[i,0] = i × gap and
F[0,j] = j × gap, then chooses the maximum of:

- diagonal: F[i-1,j-1] + s(A[i-1],B[j-1]);
- up: F[i-1,j] + gap;
- left: F[i,j-1] + gap.

Traceback starts at the bottom-right corner and consumes all residues.
Smith–Waterman initializes the borders to zero and takes the maximum of
zero and the same candidates. Traceback starts at the highest-scoring cell
and stops at zero. An empty local alignment is valid when no positive score
exists.

For tied positive candidates (or tied candidates in global mode), traceback
priority is **diagonal, then up, then left**. In local mode the first maximum
in row-major order is selected; zero stops traceback regardless of ties.

DNA uses A, C, G, T, and N. Input is case-insensitive; N is compared literally
and mismatches all different letters (N/N is an ordinary exact match, not a
wildcard). Scores must be integers, with positive match and non-positive
mismatch and gap. A gap is scored per column, with no distinction between
opening and extending it.

- A and B intervals are zero-based and half-open: [start, end).
- M = exact match, X = mismatch, D = residue in A / gap in B, I = gap in A / residue in B.
- Matches, mismatches and gaps count alignment columns, not gap runs.
- Identity is exact matches divided by all columns, including gaps, expressed
  as a percentage; empty alignments report 0%.
- Matrix rows represent A, columns represent B; the leading dash is the empty
  prefix. When both sequences are at most 20 bases the full matrix is printed;
  otherwise its dimensions, minimum, maximum and bottom-right value are shown.
  The full matrix is still computed internally for traceback.
- Every result is checked at runtime by rescoring the aligned strings and
  checking that their ungapped strings match the reported coordinate slices.

## Study results

The following table is extracted from the generated CSV, not estimated. Scores
are comparable only within a scheme; the columns are global/local.

| Pair | Default (+2/-1/-2) | Strict mismatch (+2/-4/-2) | Strict gap (+2/-1/-5) |
|---|---:|---:|---:|
| tiny | 0/2 | 0/2 | -3/2 |
| book | 5/6 | 2/6 | -1/6 |
| partial_vs_ref_a | 48/84 | 48/84 | -6/84 |
| partial_vs_ref_b | -3/20 | -42/10 | -57/14 |
| partial_vs_unrelated | 3/22 | -30/14 | -54/18 |
| homolog_vs_ref_a | 96/96 | 72/72 | 96/96 |
| random_vs_ref_a | 18/24 | -24/14 | -6/20 |

### How parameters change the selected alignment

The next table extracts the actual local traceback for the book pair under
each scoring scheme. It demonstrates that a stronger mismatch penalty can
select a shorter exact region even when the optimum score is unchanged.

| Scheme | Aligned A | Aligned B | Operations | Score | Identity |
|---|---|---|---|---:|---:|
| Default (+2/-1/-2) | `AATCTA` | `AAGATA` | `MMXXMM` | 6 | 66.67% |
| Strict mismatch (+2/-4/-2) | `ATA` | `ATA` | `MMM` | 6 | 100.00% |
| Strict gap (+2/-1/-5) | `AATCTA` | `AAGATA` | `MMXXMM` | 6 | 66.67% |

### Biological interpretation and failure analysis

- With default scoring, a partial copy has the highest global score against
  its own reference (48), higher than the other independent references.
  Local alignment recovers the exact source interval [9, 51) in the reference
  and returns a score of 84 with 100% identity. Global alignment penalizes
  the reference's unused flanking bases; the tied optimal global traceback
  can distribute gaps differently around repetitive bases even when all query
  residues match.
- The constructed homolog has a default global score of 96 and 86.67%
  identity; the independent random control scores 18 and 46.88% identity.
  This is consistent with the known synthetic substitution history, but
  similarity alone cannot establish common ancestry or biological function.
- The strict gap scheme drives the partial's own global score to -6 despite
  it being an exact fragment. It still ranks its own reference highest, but
  a positive-score cutoff would incorrectly discard it.
- The random pair returns a positive local score of 24 using the default
  scheme. This is a real failure of treating a positive local score as proof
  of biological relatedness. Local searches can find chance matching regions.
- The book local result changes from a longer imperfect region to an exact
  shorter region with a stricter mismatch penalty. Identity can increase
  without an increase in the best score.

Other limitations: the algorithms use quadratic time and space in sequence
lengths (O(mn)); limiting matrix display does not reduce computation. Only
one deterministic optimal traceback is emitted even when there are several.
The linear gap model cannot distinguish a long insertion/deletion from the
same number of separate gap bases. N is treated literally rather than
modelled as unknown. The workbench does not model evolutionary distance,
strand orientation or statistical significance. Raw scores depend on sequence
length and scoring choices. The data are synthetic and deliberately small;
the workbench is an educational demonstration, not a clinical or genome-scale
analysis tool.

## Correctness and success criteria

Run the full standard-library test suite from the project root:

```bash
python -m unittest discover -v
```

The independent exhaustive oracle enumerates every possible alignment for
all ordered pairs over A and C through length four, including empty strings.
For local alignment it enumerates alignments of all contiguous substring pairs
(including empty choices). Caching only reuses completed brute-force results;
the oracle uses neither the dynamic-programming recurrence nor the production
traceback/scoring functions. All schemes and both modes are checked. It
independently scores each returned alignment and validates coordinate slices.

The four required success tests are explicitly named in the suite: the
partial ranks highest against its own reference globally, the random control
scores lower than the related pair, local scores are nonnegative, and every
reported study score equals the traceback rescore. The known-answer and
exhaustive tests independently verify correctness.

Actual test run (complete console log also in `results/test_output.txt`):

```text
test_book_pair (tests.test_alignment.KnownAnswers.test_book_pair) ... ok
test_empty_and_negative_local (tests.test_alignment.KnownAnswers.test_empty_and_negative_local) ... ok
test_local_known_region (tests.test_alignment.KnownAnswers.test_local_known_region) ... ok
test_matrix_display_boundary (tests.test_alignment.KnownAnswers.test_matrix_display_boundary) ... ok
test_ties (tests.test_alignment.KnownAnswers.test_ties) ... ok
test_tiny_hand_calculation (tests.test_alignment.KnownAnswers.test_tiny_hand_calculation) ... ok
test_validation_and_n (tests.test_alignment.KnownAnswers.test_validation_and_n) ... ok
test_all_short_pairs_all_schemes_both_modes (tests.test_exhaustive.ExhaustiveVerification.test_all_short_pairs_all_schemes_both_modes) ... Exhaustive verification: 31 strings, 961 ordered pairs, 3 schemes, 5766 DP/oracle score comparisons.
ok
test_cli_subcommands (tests.test_integration.DataAndSuccessCriteria.test_cli_subcommands) ... ok
test_dataset_reproducibility (tests.test_integration.DataAndSuccessCriteria.test_dataset_reproducibility) ... ok
test_fasta_validation (tests.test_integration.DataAndSuccessCriteria.test_fasta_validation) ... ok
test_local_non_negative (tests.test_integration.DataAndSuccessCriteria.test_local_non_negative) ... Nonnegative local study scores: 21/21; disjoint one-base score=0
ok
test_partial_ranks_own_reference (tests.test_integration.DataAndSuccessCriteria.test_partial_ranks_own_reference) ... Global partial ranking (default): own=48, other=-3, unrelated=3
Global partial ranking (strict_mismatch): own=48, other=-42, unrelated=-30
Global partial ranking (strict_gap): own=-6, other=-57, unrelated=-54
ok
test_random_scores_lower_than_related (tests.test_integration.DataAndSuccessCriteria.test_random_scores_lower_than_related) ... Related vs random (default, global): 96 > 18
Related vs random (default, local): 96 > 24
Related vs random (strict_mismatch, global): 72 > -24
Related vs random (strict_mismatch, local): 72 > 14
Related vs random (strict_gap, global): 96 > -6
Related vs random (strict_gap, local): 96 > 20
ok
test_reported_scores_equal_recomputed (tests.test_integration.DataAndSuccessCriteria.test_reported_scores_equal_recomputed) ... Traceback score checks: 42/42 study alignments.
ok
test_study_csv_and_parameter_effect (tests.test_integration.DataAndSuccessCriteria.test_study_csv_and_parameter_effect) ... ok

----------------------------------------------------------------------
Ran 16 tests in 1.277s

OK
```

## Module map

```text
global-local-alignment-workbench/
├── alignment_workbench/
│   ├── __init__.py          # public API
│   ├── __main__.py          # argparse commands and dispatch
│   ├── scoring.py           # score schemes and DNA validation
│   ├── global_alignment.py  # Needleman–Wunsch recurrence and pointers
│   ├── local_alignment.py   # Smith–Waterman recurrence and endpoint
│   ├── traceback.py        # traceback, operations and statistics
│   ├── display.py          # CLI alignment/matrix formatting
│   ├── fasta.py            # multi-record DNA FASTA parser
│   └── study.py            # experiment pairs and CSV writer
├── data/
│   ├── generate.py         # seeded data generator
│   ├── references.fasta
│   ├── queries.fasta
│   ├── hand_a.fasta
│   └── hand_b.fasta
├── tests/
│   ├── __init__.py
│   ├── test_alignment.py   # known answers and edge cases
│   ├── test_exhaustive.py  # independent enumeration oracle
│   └── test_integration.py # data, CLI, CSV, success tests
├── results/
│   ├── study.csv
│   └── test_output.txt
├── README.md
├── LICENSE
└── .gitignore
```

## Team responsibilities

These are proposed ownership assignments for the seven team members, not
claims of individual authorship or completed contributions.

| Team member | Role | Code responsibility |
|---|---|---|
| Member 1 | Global alignment developer | `global_alignment.py`: initialization, recurrence, global endpoint. |
| Member 2 | Local alignment developer | `local_alignment.py`: recurrence, zero reset and local endpoint. |
| Member 3 | Scoring and parameters developer | `scoring.py` and scheme iteration in `study.py`. |
| Member 4 | Traceback and statistics developer | `traceback.py`: reconstruction, operations, identity, rescoring. |
| Member 5 | CLI and matrix display developer | `__main__.py` and `display.py`: commands and presentation. |
| Member 6 | Data and bioinformatics lead | `data/generate.py`, FASTA files, `fasta.py`, experimental pairs and interpretation. |
| Member 7 | Testing and integration lead | `tests/`, CSV integration validation, clean-folder checks. |

## License

MIT — copyright holder Mostafa Adel Abdelfattah. See [LICENSE](LICENSE).
