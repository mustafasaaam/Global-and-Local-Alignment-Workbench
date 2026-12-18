"""Minimal multi-record DNA FASTA reader."""

from pathlib import Path
from .scoring import normalize


def read_fasta(path: str | Path) -> dict[str, str]:
    records = {}
    identifier = None
    chunks = []

    def finish():
        if identifier is not None:
            if not chunks:
                raise ValueError(f"{path}: empty FASTA record {identifier!r}")
            records[identifier] = normalize("".join(chunks))

    with Path(path).open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, 1):
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                finish()
                header = line[1:].strip()
                if not header:
                    raise ValueError(f"{path}:{number}: empty FASTA header")
                identifier = header.split()[0]
                if identifier in records:
                    raise ValueError(f"{path}:{number}: duplicate FASTA ID {identifier!r}")
                chunks = []
            else:
                if identifier is None:
                    raise ValueError(f"{path}:{number}: sequence before FASTA header")
                chunks.append(line)
    finish()
    if not records:
        raise ValueError(f"{path}: no FASTA records")
    return records
