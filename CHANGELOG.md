# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.5] - 2026-06-04

### Added

- **Aligned reference mode** (a "Reference mode" toggle in the GUI, default still
  "Unaligned"). When the uploaded references are a multiple-sequence alignment,
  every oligo's binding site is mapped to its **alignment column**, giving one
  shared coordinate axis. Oligos that perfectly match *disjoint* subsets of the
  set (e.g. lineage-specific primer variants that never co-occur in a single
  sequence) are now placed in the same frame at the same locus, instead of being
  split into separate sub-panels.
  - Matching runs in **un-gapped space** (`iupac.degap`), so alignment gaps never
    break a perfect match; hits are mapped back to columns. Flank consensus is
    therefore column-aligned across sequences.
  - **Both strands are searched** in aligned mode (`analyze_category_aligned`):
    the orientation matching more sequences wins (ties keep the category's
    orientation), so the displayed strand and `◄`/`(rev)` marker follow the data
    rather than the category. The category still selects the frame.
  - **Equal-length QC** (`io_utils.enforce_alignment_width`): the modal row
    length is taken as the alignment width and any sequence of a different length
    is dropped, with a report of how many/which were removed.
  - The representative-sequence display mode prefers a representative whose
    binding columns are gap-free, so the highlighted bases stay clean.

### Changed

- `consensus_window` / `build_consensus` now take the forward-strand display
  string instead of an `Oligo`, so a result's resolved (possibly flipped)
  orientation flows through. `OligoResult` gained `is_reverse` / `display_seq`
  properties (falling back to the oligo's category values when unset) and
  `matched_reverse` / `matched_display_seq` fields. `layout_category` and
  `AnalysisResult` gained an `aligned` flag. The unaligned path is unchanged.

## [0.1.4] - 2026-06-04

### Added

- Template-sequence display modes (`RenderOptions.sequence_display`, selectable
  from a new "Template sequence display" radio in the GUI). The default
  **Consensus** mode is unchanged (folded IUPAC amalgam across all matches with
  the per-oligo "% of set" label). The new **Representative** mode instead shows
  a single real matching reference verbatim — flanks and binding region alike —
  and labels the row with that sequence's accession (the first matching
  reference in input order). Per the request, the coverage percentage is hidden
  per oligo in this mode. The figure and the Excel **Sketch** sheet both honour
  the mode; window geometry (flanks, binding boxes, panel alignment) is
  identical between modes.
- `analysis.choose_representative`, `analysis.representative_window`, and
  `analysis.build_representative`; `OligoResult` now carries
  `representative_name` / `representative_seq`.

## [0.1.3] - 2026-06-01

### Added

- Excel export (`assay_sketch.excel`): a formatted `.xlsx` workbook with a
  **Sketch** sheet echoing the figure (categories stacked forward → probe →
  reverse, one base per cell, binding regions filled with the oligo's highlight
  colour so blocks line up) and a **Coverage** sheet with the per-oligo summary
  table. Available via a new "Download Excel" button in the GUI.
- Dependency: `openpyxl`.

## [0.1.2] - 2026-06-01

### Added

- Real progress bar during analysis: `run_analysis` accepts a `progress(done,
  total)` callback and the GUI drives a per-oligo `st.progress` bar instead of a
  generic spinner.

### Changed

- Category display/input order is now forward primer → probe → reverse primer,
  mirroring the real assay layout (was forward → reverse → probe).
- Oligos sharing a sub-panel now stretch their consensus to span the whole
  block, so every row in a block shows the same coordinate range (flanks are
  extended from the reference, padding past sequence ends with `-`).

## [0.1.1] - 2026-05-29

### Added

- Core analysis pipeline (`assay_sketch.analysis`): perfect-match search of each
  oligo against every reference on the forward strand, with IUPAC ambiguity
  expanded for oligos only (references matched literally as A/C/G/T). Reverse
  primers are searched as their reverse complement so all hits share one
  forward-strand coordinate frame.
- Per-oligo consensus windows: binding region shows the oligo; flanks collapse
  observed reference bases into IUPAC ambiguity codes. Coverage reported as
  "% of set" per oligo plus a per-category "% not covered".
- Layout engine (`assay_sketch.layout`): positions co-occurring oligos on a
  shared axis via shared-reference offsets and splits scattered oligos into
  separate sub-panels.
- Matplotlib renderer (`assay_sketch.render`) producing a publication-style
  figure (three category frames, highlighted binding boxes, reverse-strand
  markers) with PNG/SVG/PDF export.
- Streamlit GUI (`assay_sketch.app`): FASTA text inputs per category, reference
  FASTA upload, adjustable flank/panel-gap/DPI, per-oligo colour pickers, live
  preview, and figure export. Launched via `uv run main.py`.
- Dependencies: `streamlit`, `biopython`, `matplotlib`.

## [0.1.0] - 2026-05-29

### Added

- Initial project scaffold.
