# assay-sketch

Create publication- and QM-ready figures of where PCR **primers and probes bind
on a set of reference sequences**.

Paste your forward primers, reverse primers and probes (FASTA), upload a set of
reference sequences (FASTA), and assay-sketch finds every *perfect* binding site,
summarises how much of the set each oligo covers, and draws a tidy figure with
each oligo highlighted on its consensus context.

## Run

```bash
uv sync
uv run main.py
```

This launches the Streamlit GUI in your browser.

## How it works

- **Matching is perfect-match only.** IUPAC ambiguity codes in an *oligo* expand
  to match any of their bases; *reference* sequences are matched literally — only
  `A/C/G/T` count, so an `N` or ambiguity in a reference never satisfies a
  position.
- **Reverse primers** are searched as their reverse complement so all hits live
  in one forward-strand coordinate frame; they are flagged with a `◄` marker.
- **One row per oligo.** The binding region shows the oligo itself; below it is
  a template row in one of two display modes:
  - **Consensus** (default) — a consensus across all matching references, with
    variable flank positions collapsed into IUPAC ambiguity codes, labelled with
    the oligo's `% of set` coverage.
  - **Representative** — a single real matching reference shown verbatim (flanks
    and binding region alike), labelled with that sequence's accession. The
    coverage percentage is omitted per oligo in this mode.
- **Coverage** is shown per oligo (`% of set`, in consensus mode) and per
  category (`% not covered` — references with no perfect match to any oligo in
  that category).
- **Layout.** Oligos that co-occur in references are aligned on a shared axis;
  oligos at distant loci are split into separate sub-panels.

### Reference modes

Pick a **Reference mode** in the app:

- **Unaligned** (default) — each reference is searched independently and oligos
  are positioned relative to one another only where they *co-occur* in the same
  sequence. Oligos matching disjoint subsets of the set have no shared frame.
- **Aligned (MSA)** — upload a multiple-sequence alignment (all rows the same
  length; mismatched-length rows are dropped as a quality check). Each oligo's
  binding site is mapped to its **alignment column**, so a single shared axis
  relates *every* oligo — even lineage-specific primer variants that never
  co-occur in one sequence are drawn at the same locus. Matching is run in
  un-gapped space (gaps never break a perfect match), and **both strands are
  searched**, so the displayed orientation (and the `◄`/`(rev)` marker) follows
  the data; the category only selects the frame.

## Export

Preview updates live in the app. Export as **PNG** (default), **SVG**, or
**PDF** at a selectable DPI.

## Project layout

```
main.py                     # launches the Streamlit app
src/assay_sketch/
  app.py                    # Streamlit GUI
  analysis.py               # match-finding + consensus + coverage
  layout.py                 # sub-panel arrangement
  render.py                 # matplotlib figure + export
  io_utils.py               # FASTA parsing/validation
  iupac.py                  # IUPAC ambiguity handling
```
