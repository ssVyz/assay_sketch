"""Export the analysis as a formatted ``.xlsx`` workbook.

The layout echoes the matplotlib figure (``render.py``) but adapts it to a
spreadsheet, which is more practical than a pixel-perfect copy:

* Sheet **Sketch** — categories stacked vertically (forward → probe → reverse).
  Each oligo is one row: name + a gutter label in the left columns, then the
  template sequence laid out one base per cell. The label and sequence follow
  ``options.sequence_display``: either "% of set" + the IUPAC consensus, or a
  representative reference's accession + that sequence shown verbatim. The
  binding region is filled with the oligo's highlight colour (blended toward
  white to mimic the figure's alpha), so oligos sharing a block line up
  column-for-column just like the image.
* Sheet **Coverage** — the per-oligo numeric summary table.

Reverse primers carry the same ``◄`` marker used in the figure.
"""

from __future__ import annotations

import io

from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter
from openpyxl.worksheet.worksheet import Worksheet

from .analysis import CATEGORIES, CATEGORY_LABELS, AnalysisResult
from .layout import layout_category
from .render import DISPLAY_REPRESENTATIVE, RenderOptions, assign_colors

MONO = "Consolas"  # widely available monospace on the typical target machines
SEQ_COL0 = 3  # first sequence column (A = name gutter, B = coverage)


def _argb(hex_color: str, alpha: float = 1.0, bg: tuple[int, int, int] = (255, 255, 255)) -> str:
    """``#RRGGBB`` -> openpyxl ``AARRGGBB``, optionally blended toward ``bg``.

    ``alpha`` < 1 mimics the figure's semi-transparent fill over a white page.
    """
    h = hex_color.lstrip("#")
    r, g, b = int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)
    r = round(r * alpha + bg[0] * (1 - alpha))
    g = round(g * alpha + bg[1] * (1 - alpha))
    b = round(b * alpha + bg[2] * (1 - alpha))
    return f"FF{r:02X}{g:02X}{b:02X}"


def _coverage_note(ca) -> str:
    if not ca.results:
        return "(no oligos)"
    if any(r.match_start for r in ca.results):
        return f"{ca.pct_uncovered:.1f}% not covered"
    return "no perfect match"


def _build_sketch(ws: Worksheet, analysis: AnalysisResult, colors: dict[str, str],
                  options: RenderOptions, max_gap: int) -> None:
    row = 1
    max_col = SEQ_COL0
    longest_name = len("Reverse primer")
    representative = options.sequence_display == DISPLAY_REPRESENTATIVE
    longest_label = 0 if representative else len("100.0% of set")

    if options.title:
        c = ws.cell(row, 1, options.title)
        c.font = Font(bold=True, size=14)
        row += 2

    for cat in CATEGORIES:
        ca = analysis.categories[cat]
        ws.cell(row, 1, CATEGORY_LABELS[cat]).font = Font(bold=True, size=12)
        row += 1
        ws.cell(row, 1, _coverage_note(ca)).font = Font(size=9, color="FF666666")
        row += 1

        panels = layout_category(
            ca.results, max_gap=max_gap,
            references_by_name=analysis.references_by_name,
            aligned=analysis.aligned,
        )
        for panel in panels:
            for placed in panel.placed:
                res = placed.result
                color = colors[res.oligo.name]
                argb = "FF" + color.lstrip("#")
                name = res.oligo.name + (" ◄" if res.is_reverse else "")
                longest_name = max(longest_name, len(name))

                if representative:
                    label = res.representative_name
                    seq = res.representative_seq
                else:
                    label = f"{res.pct_match:.1f}% of set"
                    seq = res.consensus
                longest_label = max(longest_label, len(label))

                ws.cell(row, 1, name).font = Font(bold=True, color=argb)
                ws.cell(row, 2, label).font = Font(size=9)

                fill = PatternFill("solid", fgColor=_argb(color, alpha=0.55))
                b0 = res.left_flank
                b1 = res.left_flank + res.binding_len
                for i, base in enumerate(seq):
                    col = SEQ_COL0 + placed.x + i
                    cell = ws.cell(row, col, base)
                    cell.alignment = Alignment(horizontal="center")
                    in_binding = b0 <= i < b1
                    cell.font = Font(name=MONO, size=10, bold=in_binding)
                    if in_binding:
                        cell.fill = fill
                    max_col = max(max_col, col)
                row += 1
            row += 1  # blank row between sub-panels
        row += 1  # extra gap between categories

    # Column widths: roomy gutter, monospace-ish narrow base cells.
    ws.column_dimensions["A"].width = longest_name + 2
    ws.column_dimensions["B"].width = longest_label + 1
    for col in range(SEQ_COL0, max_col + 1):
        ws.column_dimensions[get_column_letter(col)].width = 2.6


def _build_coverage(ws: Worksheet, analysis: AnalysisResult) -> None:
    headers = ["Category", "Oligo", "Perfect match", "% of set"]
    for j, h in enumerate(headers, start=1):
        ws.cell(1, j, h).font = Font(bold=True)
    row = 2
    for cat in CATEGORIES:
        ca = analysis.categories[cat]
        for r in ca.results:
            name = r.oligo.name + (" (rev)" if r.is_reverse else "")
            ws.cell(row, 1, CATEGORY_LABELS[cat])
            ws.cell(row, 2, name)
            ws.cell(row, 3, f"{r.n_match}/{r.n_total}")
            ws.cell(row, 4, f"{r.pct_match:.1f}%")
            row += 1
    ws.column_dimensions["A"].width = 16
    ws.column_dimensions["B"].width = 22
    ws.column_dimensions["C"].width = 14
    ws.column_dimensions["D"].width = 10
    ws.freeze_panes = "A2"


def build_workbook(
    analysis: AnalysisResult,
    options: RenderOptions | None = None,
    max_gap: int = 40,
) -> Workbook:
    """Build the formatted workbook (Sketch + Coverage sheets)."""
    options = options or RenderOptions()
    colors = assign_colors(analysis, options.colors)

    wb = Workbook()
    _build_sketch(wb.active, analysis, colors, options, max_gap)
    wb.active.title = "Sketch"
    _build_coverage(wb.create_sheet("Coverage"), analysis)
    return wb


def workbook_bytes(
    analysis: AnalysisResult,
    options: RenderOptions | None = None,
    max_gap: int = 40,
) -> bytes:
    """Serialise the workbook to ``.xlsx`` bytes for download."""
    buf = io.BytesIO()
    build_workbook(analysis, options, max_gap).save(buf)
    return buf.getvalue()
