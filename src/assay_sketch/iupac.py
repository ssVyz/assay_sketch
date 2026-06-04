"""IUPAC nucleotide ambiguity handling.

Conventions used throughout assay-sketch:

* Oligo (primer/probe) sequences may contain IUPAC ambiguity codes; each code
  expands to the set of canonical bases (A/C/G/T) it represents and matches any
  of them in a reference.
* Reference sequences are matched **literally**: only A/C/G/T count as a match.
  An ``N`` or any ambiguity code in a reference never satisfies an oligo
  position (see ``program_instructions.md`` Q4).
"""

from __future__ import annotations

import re

# Canonical IUPAC code -> set of canonical bases it represents.
IUPAC_TO_BASES: dict[str, frozenset[str]] = {
    "A": frozenset("A"),
    "C": frozenset("C"),
    "G": frozenset("G"),
    "T": frozenset("T"),
    "R": frozenset("AG"),
    "Y": frozenset("CT"),
    "S": frozenset("GC"),
    "W": frozenset("AT"),
    "K": frozenset("GT"),
    "M": frozenset("AC"),
    "B": frozenset("CGT"),
    "D": frozenset("AGT"),
    "H": frozenset("ACT"),
    "V": frozenset("ACG"),
    "N": frozenset("ACGT"),
}

# Reverse lookup: set of bases -> the most specific IUPAC code representing it.
BASES_TO_IUPAC: dict[frozenset[str], str] = {v: k for k, v in IUPAC_TO_BASES.items()}

# Complement including ambiguity codes (and gap).
_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVN-acgtryswkmbdhvn",
    "TGCAYRSWMKVHDBN-tgcayrswmkvhdbn",
)


def reverse_complement(seq: str) -> str:
    """Reverse-complement a sequence, preserving IUPAC ambiguity codes."""
    return seq.translate(_COMPLEMENT)[::-1]


# Characters treated as alignment gaps when reading an aligned FASTA.
GAP_CHARS = frozenset("-.")


def degap(seq: str) -> tuple[str, list[int]]:
    """Strip alignment gaps, returning the ungapped sequence and a column map.

    The second value maps each ungapped base index to its column in the original
    aligned ``seq``, so a match found in the ungapped sequence can be placed back
    on the shared alignment coordinate. Gap characters are ``-`` and ``.``.
    """
    bases: list[str] = []
    col_of: list[int] = []
    for col, ch in enumerate(seq):
        if ch not in GAP_CHARS:
            bases.append(ch)
            col_of.append(col)
    return "".join(bases), col_of


def collapse_bases(bases: set[str]) -> str:
    """Collapse a set of observed canonical bases into a single IUPAC code.

    Returns ``-`` for an empty set (a column with no canonical observations).
    """
    canonical = frozenset(b for b in bases if b in "ACGT")
    if not canonical:
        return "-"
    return BASES_TO_IUPAC.get(canonical, "N")


def oligo_to_regex(oligo: str) -> re.Pattern[str]:
    """Compile an oligo (5'->3') into a regex that matches the forward strand.

    Each oligo position becomes a character class of the canonical bases it
    allows, so reference ambiguity codes can never match.
    """
    parts: list[str] = []
    for ch in oligo.upper():
        allowed = IUPAC_TO_BASES.get(ch)
        if allowed is None:
            raise ValueError(f"Invalid base {ch!r} in oligo sequence {oligo!r}")
        parts.append("[" + "".join(sorted(allowed)) + "]")
    return re.compile("".join(parts))


def is_valid_oligo(seq: str) -> bool:
    """True if every character is a recognised IUPAC code."""
    return bool(seq) and all(ch in IUPAC_TO_BASES for ch in seq.upper())
