"""Generate classroom DNA strings deterministically; no external data."""

import random
from pathlib import Path

SEED = 42
ALPHABET = "ACGT"
OUT = Path(__file__).resolve().parent


def generate():
    rng = random.Random(SEED)

    def dna(length):
        # random() has a documented reproducible sequence with a compatible seeder.
        return "".join(ALPHABET[int(rng.random() * len(ALPHABET))] for _ in range(length))

    reference_a, reference_b, unrelated = (dna(60) for _ in range(3))
    partial = reference_a[9:51]
    positions = (3, 10, 17, 24, 31, 38, 45, 52)
    homolog = list(reference_a)
    for i in positions:
        choices = ALPHABET.replace(homolog[i], "")
        homolog[i] = choices[int(rng.random() * len(choices))]
    return {
        "references.fasta": {"reference_a": reference_a, "reference_b": reference_b, "unrelated": unrelated},
        "queries.fasta": {"partial_a": partial, "homolog_a": "".join(homolog), "random_control": dna(60)},
        "hand_a.fasta": {"tiny_a": "AC", "book_a": "AATCTATA"},
        "hand_b.fasta": {"tiny_b": "A", "book_b": "AAGATA"},
    }, positions


def main():
    datasets, positions = generate()
    print(f"Seed: {SEED}")
    print(f"Homolog substitution positions (zero-based): {', '.join(map(str, positions))}")
    print("Partial reference interval: [9, 51)")
    for filename, records in datasets.items():
        with (OUT / filename).open("w", encoding="utf-8", newline="\n") as handle:
            for identifier, sequence in records.items():
                handle.write(f">{identifier}\n{sequence}\n")
        print(f"{filename}: " + ", ".join(f"{key}={len(value)} bases" for key, value in records.items()))


if __name__ == "__main__":
    main()
