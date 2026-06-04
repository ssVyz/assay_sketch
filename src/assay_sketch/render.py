"""Render the analysis as a publication-style figure with matplotlib.

Layout mirrors the user's PowerPoint mock-up (``example_files/``):

* The three oligo categories sit side by side as frames separated by dashed
  vertical rules, each with a title.
* Each oligo is drawn as two monospaced lines: the highlighted oligo sequence
  on top (a coloured box positioned over its binding site) and a per-oligo
  template row below it. The template row is either the reference *consensus*
  (flanks folded to IUPAC codes) or a single *representative* matching sequence
  shown verbatim — see ``RenderOptions.sequence_display``. A left gutter holds
  the oligo name and, depending on the mode, the "% of set" coverage figure or
  the representative sequence's accession.
* Reverse-primer oligos are searched/positioned on the forward strand but
  flagged with a ``◄`` marker and a "(rev)" tag.

Everything is laid out on an integer grid of character columns × text lines;
inch dimensions are derived from the font size so the monospace glyphs align
with the highlight rectangles.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

from .analysis import CATEGORY_LABELS, CATEGORIES, AnalysisResult
from .layout import SubPanel, layout_category

# Grid -> inches. Advance width of DejaVu Sans Mono ≈ 0.6 * fontsize (pt).
FONT_SIZE = 10.0
CELL_W = 0.60 * FONT_SIZE / 72.0  # inches per column
CELL_H = 1.9 * FONT_SIZE / 72.0  # inches per text line

GUTTER_PAD = 2  # columns of padding after the label gutter
FRAME_PAD = 3  # columns of padding around a frame's sequence area
PANEL_GAP = 1  # blank lines between sub-panels

# A colour-blind-friendly default palette (Okabe-Ito + extras).
DEFAULT_PALETTE = [
    "#4C9F70", "#5B9BD5", "#E69F00", "#CC79A7", "#56B4E9",
    "#D55E00", "#009E73", "#F0E442", "#925E9F", "#0072B2",
]

# How each oligo's template row is displayed below its highlighted binding box.
DISPLAY_CONSENSUS = "consensus"  # folded IUPAC amalgam across all matches (default)
DISPLAY_REPRESENTATIVE = "representative"  # one real matching sequence, by accession


@dataclass
class RenderOptions:
    colors: dict[str, str] = field(default_factory=dict)  # oligo name -> hex
    flank_alpha: float = 0.0  # highlight only the binding region by default
    show_uncovered: bool = True
    title: str = ""
    font_size: float = FONT_SIZE
    # Template-sequence display mode (see the DISPLAY_* constants).
    sequence_display: str = DISPLAY_CONSENSUS


def assign_colors(analysis: AnalysisResult, overrides: dict[str, str]) -> dict[str, str]:
    """Stable colour per oligo name; explicit overrides win."""
    colors: dict[str, str] = {}
    i = 0
    for cat in CATEGORIES:
        for res in analysis.categories[cat].results:
            name = res.oligo.name
            if name in overrides:
                colors[name] = overrides[name]
            else:
                colors[name] = DEFAULT_PALETTE[i % len(DEFAULT_PALETTE)]
            i += 1
    return colors


def _label_for(res, options: RenderOptions) -> str:
    """Gutter label below an oligo: coverage %, or the representative accession."""
    if options.sequence_display == DISPLAY_REPRESENTATIVE:
        return res.representative_name
    return f"{res.pct_match:.1f}% of set"


def _seq_for(res, options: RenderOptions) -> str:
    """Template row shown below an oligo: IUPAC consensus or one real sequence."""
    if options.sequence_display == DISPLAY_REPRESENTATIVE:
        return res.representative_seq
    return res.consensus


def _gutter_width(analysis: AnalysisResult, options: RenderOptions) -> int:
    representative = options.sequence_display == DISPLAY_REPRESENTATIVE
    widest = 0 if representative else len("100.0% of set")
    for cat in CATEGORIES:
        for res in analysis.categories[cat].results:
            name = res.oligo.name + (" ◄" if res.is_reverse else "")
            widest = max(widest, len(name))
            if representative:
                widest = max(widest, len(res.representative_name))
    return widest + GUTTER_PAD


@dataclass
class _Frame:
    category: str
    panels: list[SubPanel]
    seq_width: int
    n_lines: int  # lines consumed by panels (excluding title block)


def _build_frames(analysis: AnalysisResult, max_gap: int) -> list[_Frame]:
    frames: list[_Frame] = []
    for cat in CATEGORIES:
        results = analysis.categories[cat].results
        panels = layout_category(
            results, max_gap=max_gap,
            references_by_name=analysis.references_by_name,
            aligned=analysis.aligned,
        )
        seq_width = max((p.width for p in panels), default=1)
        n_lines = 0
        for p in panels:
            n_lines += 2 * len(p.placed) + PANEL_GAP
        frames.append(
            _Frame(category=cat, panels=panels, seq_width=seq_width, n_lines=n_lines)
        )
    return frames


def render_figure(
    analysis: AnalysisResult,
    options: RenderOptions | None = None,
    max_gap: int = 40,
) -> "plt.Figure":
    options = options or RenderOptions()
    colors = assign_colors(analysis, options.colors)
    gutter = _gutter_width(analysis, options)
    frames = _build_frames(analysis, max_gap)

    # Title (2 lines) + per-frame title (1) + uncovered note (1) + content.
    header_lines = 2 if options.title else 0
    frame_header = 2  # frame title + uncovered note
    content_lines = max((f.n_lines for f in frames), default=1)
    total_lines = header_lines + frame_header + content_lines + 2

    # Horizontal: each frame = gutter + seq area + padding; separators between.
    frame_widths = [gutter + f.seq_width + FRAME_PAD for f in frames]
    total_cols = sum(frame_widths) + len(frames) + 2

    fig_w = max(total_cols * CELL_W, 4.0)
    fig_h = max(total_lines * CELL_H, 2.0)
    fig = plt.figure(figsize=(fig_w, fig_h))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, total_cols)
    ax.set_ylim(0, total_lines)
    ax.invert_yaxis()  # line 0 at the top
    ax.axis("off")

    fs = options.font_size
    mono = {"family": "monospace", "fontsize": fs}

    y = 1.0
    if options.title:
        ax.text(1, y, options.title, fontsize=fs + 4, fontweight="bold",
                family="sans-serif", va="center")
        y += header_lines

    frame_x = 1
    for fi, frame in enumerate(frames):
        cat = frame.category
        ca = analysis.categories[cat]
        seq_x0 = frame_x + gutter

        # Frame title + uncovered note.
        ax.text(frame_x, y, CATEGORY_LABELS[cat], fontsize=fs + 2,
                family="sans-serif", fontweight="bold", va="center")
        note_y = y + 1
        if options.show_uncovered and ca.results:
            if any(r.match_start for r in ca.results):
                ax.text(frame_x, note_y,
                        f"{ca.pct_uncovered:.1f}% not covered",
                        fontsize=fs - 1, family="sans-serif",
                        color="#666666", va="center")
            else:
                ax.text(frame_x, note_y, "no perfect match",
                        fontsize=fs - 1, family="sans-serif",
                        color="#999999", va="center")
        elif not ca.results:
            ax.text(frame_x, note_y, "(no oligos)", fontsize=fs - 1,
                    family="sans-serif", color="#999999", va="center")

        # Panels.
        row = y + frame_header
        for panel in frame.panels:
            for placed in panel.placed:
                res = placed.result
                color = colors[res.oligo.name]
                is_rev = res.is_reverse

                # --- top line: oligo name + highlighted oligo box ---
                name = res.oligo.name + (" ◄" if is_rev else "")
                ax.text(frame_x, row, name, color=color, fontweight="bold",
                        va="center", **mono)
                binding_col = seq_x0 + placed.x + res.left_flank
                ax.add_patch(Rectangle(
                    (binding_col, row - 0.5), res.binding_len, 1.0,
                    facecolor=color, alpha=0.55,
                    edgecolor=color, linewidth=0.8,
                    linestyle="--" if is_rev else "solid",
                ))
                ax.text(binding_col, row, res.display_seq,
                        va="center", ha="left", **mono)

                # --- bottom line: row label + template sequence ---
                ax.text(frame_x, row + 1, _label_for(res, options), color="#222222",
                        va="center", **mono)
                ax.text(seq_x0 + placed.x, row + 1, _seq_for(res, options),
                        color="#222222", va="center", ha="left", **mono)

                row += 2
            row += PANEL_GAP

        # Dashed separator after every frame except the last.
        if fi < len(frames) - 1:
            sep_x = frame_x + frame_widths[fi] + 0.5
            ax.plot([sep_x, sep_x], [y - 0.5, total_lines - 1],
                    linestyle="--", color="#9aa0a6", linewidth=1.0)

        frame_x += frame_widths[fi] + 1

    return fig


def save_figure(fig: "plt.Figure", path: str, dpi: int = 300) -> None:
    fig.savefig(path, dpi=dpi, bbox_inches="tight", facecolor="white")


def figure_bytes(fig: "plt.Figure", fmt: str = "png", dpi: int = 300) -> bytes:
    import io

    buf = io.BytesIO()
    fig.savefig(buf, format=fmt, dpi=dpi, bbox_inches="tight", facecolor="white")
    return buf.getvalue()
