"""Streamlit GUI for assay-sketch.

Run via ``uv run main.py`` (which launches ``streamlit run`` on this module).
"""

from __future__ import annotations

import sys
from pathlib import Path

# Allow running as a bare script (streamlit executes the file directly).
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import streamlit as st

from assay_sketch import __version__
from assay_sketch.analysis import CATEGORIES, CATEGORY_LABELS, Oligo, run_analysis
from assay_sketch.io_utils import (
    enforce_alignment_width,
    parse_fasta_text,
    parse_reference_fasta,
    validate_oligos,
)
from assay_sketch.excel import workbook_bytes
from assay_sketch.render import (
    DEFAULT_PALETTE,
    DISPLAY_CONSENSUS,
    DISPLAY_REPRESENTATIVE,
    RenderOptions,
    figure_bytes,
    render_figure,
)

XLSX_MIME = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"

st.set_page_config(page_title="assay-sketch", layout="wide")


# --- example prefilled inputs -------------------------------------------------
EXAMPLE = {
    "forward": ">Tgt-fwd1\nATCCCGATATTTACCC\n>Tgt-fwd2\nGACCCGTAGGAGC",
    "reverse": ">Tgt-rev1\nGGATCCGTAACTGGCAACGT",
    "probe": ">Tgt-probe1\nTGGTAGGGCGTAGGTAT",
}


def _collect_oligos() -> tuple[list[Oligo], list[str]]:
    oligos: list[Oligo] = []
    errors: list[str] = []
    for cat in CATEGORIES:
        text = st.session_state.get(f"oligo_{cat}", "")
        records = parse_fasta_text(text)
        errors.extend(f"[{CATEGORY_LABELS[cat]}] {e}" for e in validate_oligos(records))
        for rec in records:
            oligos.append(Oligo(name=rec.name, seq=rec.seq, category=cat))
    names = [o.name for o in oligos]
    dupes = {n for n in names if names.count(n) > 1}
    if dupes:
        errors.append(f"Oligo names must be unique across all categories: {', '.join(sorted(dupes))}")
    return oligos, errors


def main() -> None:
    st.title("🧬 assay-sketch")
    st.caption(
        f"v{__version__} — visualize primer & probe binding sites on a reference set"
    )

    # ---------------- Inputs ----------------
    st.header("1 · Inputs")

    if st.button("Load example oligos"):
        for cat in CATEGORIES:
            st.session_state[f"oligo_{cat}"] = EXAMPLE[cat]

    cols = st.columns(3)
    for col, cat in zip(cols, CATEGORIES):
        with col:
            st.text_area(
                f"{CATEGORY_LABELS[cat]}s (FASTA)",
                key=f"oligo_{cat}",
                height=160,
                placeholder=">name\nACGT...",
            )

    uploaded = st.file_uploader(
        "Reference sequences (FASTA)", type=["fasta", "fa", "fna", "txt", "aln"]
    )
    ref_mode = st.radio(
        "Reference mode",
        ["unaligned", "aligned"],
        format_func=lambda m: {
            "unaligned": "Unaligned references (perfect-match search)",
            "aligned": "Aligned references / MSA (shared column coordinates)",
        }[m],
        horizontal=True,
        help=(
            "Unaligned: each reference is searched independently and oligos are "
            "placed relative to one another only where they co-occur in the same "
            "sequence. Aligned: upload a multiple-sequence alignment (all rows "
            "the same length); every oligo's position maps to an alignment "
            "column, so oligos matching different sequence subsets still share a "
            "frame. In aligned mode both strands are searched and the matched "
            "orientation is shown (the category only picks the frame)."
        ),
    )

    # ---------------- Settings ----------------
    st.header("2 · Settings")
    s1, s2, s3 = st.columns(3)
    with s1:
        flank = st.slider("Flank size (bases shown either side)", 0, 40, 10)
    with s2:
        max_gap = st.slider("Max gap before splitting panels (columns)", 5, 200, 40)
    with s3:
        dpi = st.select_slider("Export DPI", [100, 150, 200, 300, 600], value=300)
    title = st.text_input("Figure title (optional)", "")
    display_mode = st.radio(
        "Template sequence display",
        [DISPLAY_CONSENSUS, DISPLAY_REPRESENTATIVE],
        format_func=lambda m: {
            DISPLAY_CONSENSUS: "Consensus across matches (IUPAC codes in flanks, % of set)",
            DISPLAY_REPRESENTATIVE: "Single representative sequence (labelled by accession)",
        }[m],
        horizontal=True,
        help=(
            "Consensus folds every matching reference into one line with IUPAC "
            "ambiguity codes. Representative instead shows one real matching "
            "sequence verbatim, labelled by its accession (no coverage %)."
        ),
    )

    oligos, errors = _collect_oligos()

    # ---------------- Colours ----------------
    if oligos:
        with st.expander("Highlight colours", expanded=False):
            color_cols = st.columns(min(4, len(oligos)))
            for i, o in enumerate(oligos):
                default = DEFAULT_PALETTE[i % len(DEFAULT_PALETTE)]
                with color_cols[i % len(color_cols)]:
                    st.color_picker(o.name, default, key=f"color_{o.name}")

    # ---------------- Run ----------------
    st.header("3 · Analyse")
    if errors:
        for e in errors:
            st.error(e)

    run = st.button("Run analysis", type="primary", disabled=bool(errors) or not oligos)

    if run:
        if uploaded is None:
            st.warning("Please upload a reference FASTA file first.")
            return
        references = parse_reference_fasta(uploaded.getvalue())
        if not references:
            st.error("No sequences found in the uploaded reference file.")
            return

        aligned = ref_mode == "aligned"
        if aligned:
            references, dropped, width = enforce_alignment_width(references)
            if not references:
                st.error("Could not determine a common alignment width.")
                return
            if dropped:
                shown = ", ".join(dropped[:10]) + (" …" if len(dropped) > 10 else "")
                st.warning(
                    f"Alignment width = {width} columns. Dropped {len(dropped)} "
                    f"sequence(s) not matching that length: {shown}"
                )
            else:
                st.caption(
                    f"Alignment width = {width} columns; "
                    f"all {len(references)} sequences kept."
                )

        progress = st.progress(0.0, text=f"Searching {len(references)} references…")

        def _on_progress(done: int, total: int) -> None:
            frac = done / total if total else 1.0
            progress.progress(
                frac, text=f"Searching {len(references)} references… ({done}/{total} oligos)"
            )

        analysis = run_analysis(
            oligos, references, flank=flank, progress=_on_progress, aligned=aligned
        )
        progress.empty()
        st.session_state["analysis"] = analysis
        st.session_state["render_cfg"] = {
            "flank": flank,
            "max_gap": max_gap,
            "dpi": dpi,
            "title": title,
        }

    # ---------------- Results ----------------
    analysis = st.session_state.get("analysis")
    if analysis is None:
        st.info("Enter oligos, upload a reference FASTA, then run the analysis.")
        return

    st.header("4 · Results")
    mode_note = " (aligned / column coordinates)" if analysis.aligned else ""
    st.write(
        f"Analysed **{analysis.n_references}** reference sequences{mode_note}."
    )

    # Coverage summary.
    rows = []
    for cat in CATEGORIES:
        ca = analysis.categories[cat]
        for r in ca.results:
            rows.append({
                "Category": CATEGORY_LABELS[cat],
                "Oligo": r.oligo.name + (" (rev)" if r.is_reverse else ""),
                "Perfect match": f"{r.n_match}/{r.n_total}",
                "% of set": f"{r.pct_match:.1f}%",
            })
    if rows:
        st.dataframe(rows, use_container_width=True, hide_index=True)

    overrides = {o.name: st.session_state.get(f"color_{o.name}") for o in oligos}
    cfg = st.session_state.get("render_cfg", {})
    opts = RenderOptions(
        colors={k: v for k, v in overrides.items() if v},
        title=cfg.get("title", ""),
        sequence_display=display_mode,
    )
    fig = render_figure(analysis, opts, max_gap=cfg.get("max_gap", 40))

    st.pyplot(fig, use_container_width=True)

    # Downloads.
    st.subheader("Export")
    d1, d2, d3, d4 = st.columns(4)
    dpi = cfg.get("dpi", 300)
    max_gap = cfg.get("max_gap", 40)
    with d1:
        st.download_button("Download PNG", figure_bytes(fig, "png", dpi),
                           file_name="assay_sketch.png", mime="image/png")
    with d2:
        st.download_button("Download SVG", figure_bytes(fig, "svg", dpi),
                           file_name="assay_sketch.svg", mime="image/svg+xml")
    with d3:
        st.download_button("Download PDF", figure_bytes(fig, "pdf", dpi),
                           file_name="assay_sketch.pdf", mime="application/pdf")
    with d4:
        st.download_button("Download Excel",
                           workbook_bytes(analysis, opts, max_gap=max_gap),
                           file_name="assay_sketch.xlsx", mime=XLSX_MIME)


main()
