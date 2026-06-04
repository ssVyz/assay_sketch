"""Arrange a category's oligos into sub-panels with a shared coordinate axis.

In the **unaligned** mode oligos are positioned relative to each other using
references in which they *co-occur*: if oligo A and B both match reference R,
their relative offset is ``start_B - start_A`` in R. Oligos linked (directly or
transitively) by shared references form a connected component sharing one
coordinate frame. Within a component, a large coordinate gap between
consecutive oligo windows splits it into separate sub-panels (the "scattered
oligos" case from Q5a).

In the **aligned** mode every oligo already sits on one shared axis — the
alignment column — so co-occurrence is unnecessary: each oligo is placed at its
binding-start column directly, and only the ``max_gap`` rule splits sub-panels.
This is what lets oligos matching disjoint reference subsets share a frame.
"""

from __future__ import annotations

from dataclasses import dataclass
from statistics import median

from .analysis import OligoResult, build_representative, consensus_window
from .io_utils import FastaRecord


@dataclass
class PlacedOligo:
    result: OligoResult
    x: int  # column index of the consensus window's left edge within its panel


@dataclass
class SubPanel:
    placed: list[PlacedOligo]

    @property
    def width(self) -> int:
        return max((p.x + len(p.result.consensus) for p in self.placed), default=0)


def _relative_offset(a: OligoResult, b: OligoResult) -> int | None:
    """Median (start_b - start_a) over references where both oligos match."""
    shared = set(a.match_start) & set(b.match_start)
    if not shared:
        return None
    return round(median(b.match_start[r] - a.match_start[r] for r in shared))


def _connected_components(results: list[OligoResult]) -> list[list[int]]:
    """Group oligo indices by shared-reference connectivity (union-find)."""
    n = len(results)
    parent = list(range(n))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i: int, j: int) -> None:
        parent[find(i)] = find(j)

    for i in range(n):
        for j in range(i + 1, n):
            if set(results[i].match_start) & set(results[j].match_start):
                union(i, j)

    groups: dict[int, list[int]] = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def _place_indices_by_coord(
    matched: list[OligoResult],
    indices: list[int],
    coord: dict[int, int],
    max_gap: int,
) -> list[SubPanel]:
    """Place ``indices`` on one shared axis given their binding-start ``coord``.

    Converts binding-start coordinates to window-left coordinates (subtracting
    each oligo's flank), then splits into sub-panels wherever consecutive
    windows sit more than ``max_gap`` columns apart. Returns normalised panels.
    """
    members = sorted(indices, key=lambda i: coord[i])
    win_left = {i: coord[i] - matched[i].left_flank for i in members}
    base = min(win_left.values())

    panels: list[SubPanel] = []
    current: list[PlacedOligo] = []
    prev_end: int | None = None
    for i in members:
        left = win_left[i] - base
        right = left + len(matched[i].consensus)
        if prev_end is not None and left - prev_end > max_gap:
            panels.append(_normalise(current))
            current = []
        current.append(PlacedOligo(result=matched[i], x=left))
        prev_end = right if prev_end is None else max(prev_end, right)
    if current:
        panels.append(_normalise(current))
    return panels


def layout_category(
    results: list[OligoResult],
    max_gap: int = 40,
    references_by_name: dict[str, FastaRecord] | None = None,
    aligned: bool = False,
) -> list[SubPanel]:
    """Lay out one category's oligos into sub-panels.

    ``max_gap`` is the number of intervening columns between two oligo windows
    above which they are split into separate sub-panels.

    When ``aligned`` is True, oligo coordinates are alignment columns and every
    oligo is placed on one shared axis directly (no co-occurrence needed).
    Otherwise the shared axis is reconstructed per connected component from
    co-occurrence offsets.

    When ``references_by_name`` is given, every oligo sharing a sub-panel has
    its consensus stretched to span the whole panel, so all rows in a block
    display the same coordinate range (see :func:`stretch_panel`).
    """
    matched = [r for r in results if r.match_start]
    if not matched:
        return []

    panels: list[SubPanel] = []
    if aligned:
        # One shared axis already: place each oligo at its (median) binding
        # column. The median is robust to the odd off-by-one from internal gaps.
        coord = {
            i: round(median(r.match_start.values()))
            for i, r in enumerate(matched)
        }
        panels = _place_indices_by_coord(
            matched, list(range(len(matched))), coord, max_gap
        )
    else:
        for comp in _connected_components(matched):
            # Assign each oligo a binding-start coordinate on a shared axis by
            # BFS from the first node using pairwise offsets.
            coord = {comp[0]: 0}
            frontier = [comp[0]]
            while frontier:
                cur = frontier.pop()
                for other in comp:
                    if other in coord:
                        continue
                    off = _relative_offset(matched[cur], matched[other])
                    if off is not None:
                        coord[other] = coord[cur] + off
                        frontier.append(other)
            # Any stragglers not reachable via offsets (shouldn't happen within
            # a component, but be safe): drop them onto the end.
            for idx in comp:
                coord.setdefault(idx, max(coord.values()) + max_gap + 1)
            panels.extend(_place_indices_by_coord(matched, comp, coord, max_gap))

    if references_by_name is not None:
        for panel in panels:
            stretch_panel(panel, references_by_name)

    return panels


def _normalise(placed: list[PlacedOligo]) -> SubPanel:
    """Shift a sub-panel so its leftmost window starts at column 0."""
    base = min(p.x for p in placed)
    for p in placed:
        p.x -= base
    placed.sort(key=lambda p: p.x)
    return SubPanel(placed=placed)


def stretch_panel(
    panel: SubPanel, references_by_name: dict[str, FastaRecord]
) -> None:
    """Extend every oligo in ``panel`` so its consensus spans the full panel.

    Each oligo keeps its binding column but its flanks grow (left and right) to
    cover the panel's whole coordinate range, rebuilding both the consensus and
    the representative-sequence windows from the reference bases. Columns past a
    reference's ends render as ``-``. For a single-oligo panel this reproduces
    the original window unchanged.
    """
    width = panel.width
    for p in panel.placed:
        res = p.result
        binding_col = p.x + res.left_flank
        left = binding_col
        right = width - binding_col - res.binding_len
        res.consensus = consensus_window(
            res.display_seq, references_by_name, res.match_start, left, right
        )
        res.representative_seq = build_representative(
            res, references_by_name, left, right
        )
        res.left_flank = left
        p.x = 0
