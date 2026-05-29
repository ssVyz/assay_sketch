"""Parsing of FASTA input from the app (oligos pasted as text, references uploaded)."""

from __future__ import annotations

import io
from dataclasses import dataclass

from Bio import SeqIO

from .iupac import is_valid_oligo


@dataclass(frozen=True)
class FastaRecord:
    name: str
    seq: str


def parse_fasta_text(text: str) -> list[FastaRecord]:
    """Parse FASTA text.

    Tolerant of input without a header line: a bare sequence (no leading ``>``)
    is accepted as a single unnamed record so users can paste just a sequence.
    """
    text = text.strip()
    if not text:
        return []

    if not text.startswith(">"):
        # Bare sequence(s): treat the whole block as one record.
        seq = "".join(text.split())
        return [FastaRecord(name="seq1", seq=seq.upper())]

    records: list[FastaRecord] = []
    for rec in SeqIO.parse(io.StringIO(text), "fasta"):
        records.append(FastaRecord(name=rec.id, seq=str(rec.seq).upper()))
    return records


def validate_oligos(records: list[FastaRecord]) -> list[str]:
    """Return a list of human-readable validation errors for oligo records."""
    errors: list[str] = []
    seen: set[str] = set()
    for rec in records:
        if not is_valid_oligo(rec.seq):
            bad = sorted({c for c in rec.seq.upper() if c not in "ACGTRYSWKMBDHVN"})
            errors.append(f"'{rec.name}' contains invalid characters: {', '.join(bad)}")
        if rec.name in seen:
            errors.append(f"Duplicate oligo name '{rec.name}'.")
        seen.add(rec.name)
    return errors


def parse_reference_fasta(data: bytes | str) -> list[FastaRecord]:
    """Parse an uploaded reference FASTA (bytes from an upload or a string)."""
    if isinstance(data, bytes):
        data = data.decode("utf-8", errors="replace")
    records: list[FastaRecord] = []
    for rec in SeqIO.parse(io.StringIO(data), "fasta"):
        records.append(FastaRecord(name=rec.id, seq=str(rec.seq).upper()))
    return records
