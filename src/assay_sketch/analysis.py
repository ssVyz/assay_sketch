"""Core analysis: find oligo binding sites and build consensus display windows.

The pipeline (see ``program_instructions.md``):

1. For every oligo, search each reference on the forward strand for *perfect*
   matches (oligo ambiguity codes expand; reference must be literal A/C/G/T).
   Reverse primers are searched as their reverse complement so all coordinates
   live in one forward-strand frame; they are flagged ``is_reverse``.
2. Each oligo becomes a single display row. The binding region shows the oligo
   itself; the flanks are collapsed across all matching references into IUPAC
   ambiguity codes (one consensus line per oligo).
3. Coverage: fraction of references with at least one perfect match. References
   matching none of a category's oligos are reported as "not covered".
"""

from __future__ import annotations

from dataclasses import dataclass, field

from .io_utils import FastaRecord
from .iupac import collapse_bases, oligo_to_regex, reverse_complement

CATEGORIES = ("forward", "reverse", "probe")
CATEGORY_LABELS = {
    "forward": "Forward primer",
    "reverse": "Reverse primer",
    "probe": "Probe",
}


@dataclass(frozen=True)
class Oligo:
    name: str
    seq: str  # as entered, 5'->3'
    category: str  # 'forward' | 'reverse' | 'probe'

    @property
    def is_reverse(self) -> bool:
        return self.category == "reverse"

    @property
    def search_seq(self) -> str:
        """Sequence to search on the forward reference strand."""
        return reverse_complement(self.seq) if self.is_reverse else self.seq

    @property
    def display_seq(self) -> str:
        """Oligo as it appears on the forward strand (for the binding columns)."""
        return self.search_seq.upper()


@dataclass
class OligoResult:
    oligo: Oligo
    n_total: int
    n_match: int  # references with >= 1 perfect match
    # First match start (forward-strand coord) per matching reference id.
    match_start: dict[str, int] = field(default_factory=dict)
    # Consensus display window.
    consensus: str = ""  # flanks = IUPAC consensus, binding = oligo display_seq
    binding_start: int = 0  # index of the oligo within `consensus`
    left_flank: int = 0  # actual left-flank length used

    @property
    def pct_match(self) -> float:
        return 100.0 * self.n_match / self.n_total if self.n_total else 0.0

    @property
    def binding_len(self) -> int:
        return len(self.oligo.display_seq)


def find_matches(search_seq: str, references: list[FastaRecord]) -> dict[str, list[int]]:
    """Return {ref_name: [match_start, ...]} for perfect matches on each reference."""
    pattern = oligo_to_regex(search_seq)
    hits: dict[str, list[int]] = {}
    for ref in references:
        starts = [m.start() for m in pattern.finditer(ref.seq)]
        if starts:
            hits[ref.name] = starts
    return hits


def build_consensus(
    oligo: Oligo,
    references_by_name: dict[str, FastaRecord],
    match_start: dict[str, int],
    flank: int,
) -> tuple[str, int, int]:
    """Build the per-oligo consensus window.

    Returns ``(consensus, binding_start, left_flank)``. Flank columns collapse
    the observed reference bases into IUPAC codes; binding columns use the
    oligo's forward-strand sequence verbatim.
    """
    display = oligo.display_seq
    blen = len(display)

    # Determine the largest left/right flank actually available across matches
    # (clipped at sequence ends), capped at `flank`.
    left = flank
    right = flank
    for name, start in match_start.items():
        ref = references_by_name[name]
        left = min(left, start)
        right = min(right, len(ref.seq) - (start + blen))
    left = max(left, 0)
    right = max(right, 0)

    # Collect observed bases per flank column.
    left_cols: list[set[str]] = [set() for _ in range(left)]
    right_cols: list[set[str]] = [set() for _ in range(right)]
    for name, start in match_start.items():
        seq = references_by_name[name].seq
        for i in range(left):
            left_cols[i].add(seq[start - left + i])
        for i in range(right):
            right_cols[i].add(seq[start + blen + i])

    left_str = "".join(collapse_bases(c) for c in left_cols)
    right_str = "".join(collapse_bases(c) for c in right_cols)
    consensus = left_str + display + right_str
    return consensus, left, left


def analyze_category(
    oligos: list[Oligo],
    references: list[FastaRecord],
    flank: int,
) -> list[OligoResult]:
    references_by_name = {r.name: r for r in references}
    n_total = len(references)
    results: list[OligoResult] = []
    for oligo in oligos:
        all_hits = find_matches(oligo.search_seq, references)
        first_starts = {name: starts[0] for name, starts in all_hits.items()}
        res = OligoResult(
            oligo=oligo,
            n_total=n_total,
            n_match=len(first_starts),
            match_start=first_starts,
        )
        if first_starts:
            consensus, binding_start, left = build_consensus(
                oligo, references_by_name, first_starts, flank
            )
            res.consensus = consensus
            res.binding_start = binding_start
            res.left_flank = left
        results.append(res)
    return results


@dataclass
class CategoryAnalysis:
    category: str
    results: list[OligoResult]
    n_total: int
    n_uncovered: int  # references matching none of this category's oligos

    @property
    def pct_uncovered(self) -> float:
        return 100.0 * self.n_uncovered / self.n_total if self.n_total else 0.0


@dataclass
class AnalysisResult:
    categories: dict[str, CategoryAnalysis]
    n_references: int


def run_analysis(
    oligos: list[Oligo],
    references: list[FastaRecord],
    flank: int = 10,
) -> AnalysisResult:
    """Run the full analysis across all categories."""
    by_cat: dict[str, list[Oligo]] = {c: [] for c in CATEGORIES}
    for o in oligos:
        by_cat[o.category].append(o)

    n_total = len(references)
    categories: dict[str, CategoryAnalysis] = {}
    for cat in CATEGORIES:
        cat_oligos = by_cat[cat]
        results = analyze_category(cat_oligos, references, flank)
        covered: set[str] = set()
        for r in results:
            covered.update(r.match_start.keys())
        n_uncovered = n_total - len(covered) if cat_oligos else 0
        categories[cat] = CategoryAnalysis(
            category=cat,
            results=results,
            n_total=n_total,
            n_uncovered=n_uncovered,
        )
    return AnalysisResult(categories=categories, n_references=n_total)
