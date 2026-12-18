"""TransMeth app: PMS subtypes of ccRCC from tumor RNA or DNA methylation, without code.

Theme: .streamlit/config.toml next to this file (CEA red sidebar and buttons, subtype colors from the
manuscript figures).
"""
from __future__ import annotations

import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import streamlit as st

import transmeth as tm
from transmeth import _assets
from transmeth import io as tio

HERE = Path(__file__).parent
ORDER = ["PMS-Low", "PMS-Int", "PMS-High"]  # left to right, as the score runs from 0 to 1
COLORS = {"PMS-High": "#C0392B", "PMS-Int": "#E67E22", "PMS-Low": "#2980B9"}
BADGE = {"PMS-High": "red", "PMS-Int": "orange", "PMS-Low": "blue"}
MEANING = {
    "PMS-High": "Aggressive; low angiogenesis, high proliferation",
    "PMS-Int": "Intermediate",
    "PMS-Low": "High angiogenesis; better prognosis",
}
RNA, METH = "RNA expression", "DNA methylation"
WARN = ":orange[:material/warning:]"

st.set_page_config(page_title="TransMeth: PMS subtypes of ccRCC", page_icon=":material/genetics:", layout="wide")
st.logo(str(HERE / "assets" / "logo.svg"), size="large", icon_image=str(HERE / "assets" / "logo_icon.svg"))


def beeswarm(scores: pd.Series, width_px: int = 900, max_px: int = 260) -> tuple[np.ndarray, float]:
    """Stack level of each dot so that dots of diameter d px do not overlap (same rule as the offline app).

    Returns the level of each score (in the order of `scores`) and the dot diameter in px; dots shrink
    for large cohorts so that the stack stays below `max_px`.
    """
    order = np.argsort(scores.to_numpy(), kind="stable")
    x = scores.to_numpy()[order] * width_px
    d = 10.0
    while True:
        level, top = np.empty(len(x), dtype=int), []
        for i, cx in enumerate(x):
            j = 0
            while j < len(top) and cx - top[j] < d:
                j += 1
            if j < len(top):
                top[j] = cx
            else:
                top.append(cx)
            level[i] = j
        if len(top) * d <= max_px or d <= 3:
            break
        d = max(3.0, d * 0.8)
    out = np.empty(len(x), dtype=int)
    out[order] = level
    return out, d


@st.cache_data(show_spinner=False)
def example(model: str) -> pd.DataFrame:
    return tio.read_table(_assets.path("example_rna.csv" if model == RNA else "example_pms.csv.gz"))


# ── sidebar: model and settings ─────────────────────────────────────────────
with st.sidebar:
    model = st.segmented_control("Model", [RNA, METH], default=RNA, required=True, key="model", width="stretch")
    # :small[] instead of st.caption: caption text is faded and too pale on the red sidebar.
    st.markdown(":small[TransMeth infers the subtype from tumor RNA.]" if model == RNA else
                ":small[The PMS classifier assigns the subtype from promoter methylation of KEGG pathways.]")
    if model == RNA:
        platform = st.segmented_control("Platform", ["RNA-seq", "Microarray"], default="RNA-seq",
                                        required=True, key="platform", width="stretch")
        batch = st.toggle("Batch correction (ComBat)", value=False, key="batch",
                          help="Off by default: each tumor is scored on its own, as for the validation cohort "
                               "in the paper. Turn on for a genome-wide cohort of about 50 tumors or more, to "
                               "harmonize it to the reference (TCGA for RNA-seq, Sato et al. for microarray), "
                               "as was done for the clinical trials.")
        allow_missing = st.toggle("Score with missing model genes", value=False, key="allow_missing",
                                  help="Gene pairs with a missing gene are set to 0. Labels become unreliable.")
    orient = st.selectbox("Table orientation", ["Detect automatically", "Features in rows", "Samples in rows"],
                          key="orient")
    st.space("medium")
    with st.expander("About", icon=":material/info:"):
        st.caption(f"TransMeth {tm.__version__}. For research use only: validated retrospectively, "
                   "not a medical device, not for treatment decisions.")
        st.caption("Package and documentation: [GitHub](https://github.com/trinhthechuong/TransMeth)")

# ── header ──────────────────────────────────────────────────────────────────
st.title("Pathway methylation subtypes of ccRCC")
with st.container(horizontal=True, gap="small"):
    st.badge("Research use only", icon=":material/science:", color="gray")
    st.badge("TransMeth" if model == RNA else "PMS classifier", icon=":material/model_training:", color="primary")
st.caption("Assign clear cell renal cell carcinomas to PMS-High, PMS-Int or PMS-Low "
           + ("from tumor RNA." if model == RNA else "from DNA methylation (450K, EPIC or EPIC v2)."))

with st.expander("What do the subtypes mean?", icon=":material/help:"):
    st.markdown(
        ":red-badge[PMS-High] aggressive tumors with low angiogenesis and high proliferation. In retrospective "
        "analyses of four randomized trials, these patients had longer progression-free survival with immune "
        "checkpoint inhibitor–based therapy than with the comparator.\n\n"
        ":orange-badge[PMS-Int] intermediate.\n\n"
        ":blue-badge[PMS-Low] tumors with high angiogenesis; no benefit of immune checkpoint inhibitor–based "
        "therapy was detected in this group.\n\n"
        "The TransMeth score is the predicted probability of PMS-High: PMS-Low below 0.47, PMS-High from 0.68.")

# ── data ────────────────────────────────────────────────────────────────────
st.header("Data", icon=":material/table_view:")
with st.container(border=True):
    source = st.segmented_control("Source", ["Upload a file", "Example data"], default="Upload a file",
                                  required=True, key="source")
    df = None
    if source == "Upload a file":
        up = st.file_uploader(
            "Gene expression: genes (HGNC symbols) in rows, tumors in columns" if model == RNA
            else "Beta values: Illumina probes in rows, tumors in columns",
            type=["csv", "tsv", "txt", "gz", "xlsx"], key="upload",
            help="TPM/FPKM or normalized microarray values, linear or log2." if model == RNA else
                 "Beta values after your usual quality control and normalization (BMIQ in the paper).")
        if up is not None:
            try:
                df = tio.read_table(up)
            except Exception as e:  # noqa: BLE001
                st.error(f"The file could not be read: {e}", icon=":material/error:")
    else:
        df = example(model)
        st.caption("Twenty CPTAC tumors, the external validation cohort of both models.")

    run = False
    if df is not None:
        features = tm.load_transmeth().genes if model == RNA else set(_assets.probe_gene_map().probe_id)
        sir = {"Detect automatically": None, "Features in rows": False, "Samples in rows": True}[orient]
        oriented = tio.orient(df, features, sir)
        n_tumors = oriented.shape[1]
        st.caption(f":material/check: {n_tumors} tumors detected; all of them will be scored.")
        with st.expander("Preview", icon=":material/visibility:"):
            st.dataframe(oriented.head(10), alt=f"First rows of the table, all {n_tumors} tumors as columns")
            st.caption("First rows of the table; scroll sideways to see every tumor.")
        run = st.button("Assign subtypes", type="primary", icon=":material/play_arrow:", key="run")

if df is None:
    st.caption("Upload a table or choose the example data to continue.")
    st.stop()

if run:
    samples_in_rows = {"Detect automatically": None, "Features in rows": False, "Samples in rows": True}[orient]
    try:
        with warnings.catch_warnings(), st.spinner("Scoring tumors…"):
            warnings.simplefilter("ignore", tm.qc.QCWarning)
            if model == RNA:
                res = tm.predict_rna(df, platform={"RNA-seq": "rnaseq", "Microarray": "microarray"}[platform],
                                     batch_correction=batch, allow_missing=allow_missing,
                                     samples_in_rows=samples_in_rows)
            else:
                res = tm.predict_pms(df, samples_in_rows=samples_in_rows)
        st.session_state["result"] = (model, res)
    except (ValueError, KeyError) as e:
        st.session_state.pop("result", None)
        st.error(str(e).strip("'\""), title="Could not score the tumors", icon=":material/error:")

if "result" not in st.session_state or st.session_state["result"][0] != model:
    st.stop()
_, res = st.session_state["result"]
table, qc = res.table.reset_index(), res.qc

# ── results ─────────────────────────────────────────────────────────────────
st.header("Results", icon=":material/insights:")
counts = {lab: int((table["subtype"] == lab).sum()) for lab in ORDER}
n = len(table)
summary = ", ".join(f"{counts[lab]} {lab}" for lab in ORDER)
for col, lab in zip(st.columns(3, gap="medium"), ORDER, strict=True):
    with col:
        with st.container(border=True, height="stretch"):
            st.badge(lab, color=BADGE[lab])
            st.metric(f"{lab} tumors", counts[lab], label_visibility="collapsed")
            st.caption(f"{counts[lab] / n:.0%} of {n} tumors · {MEANING[lab]}")

with st.container(border=True):
    if model == RNA:
        st.subheader("TransMeth score")
        level, d = beeswarm(table["score"])
        n_levels = int(level.max()) + 1
        dots = table[["sample", "score", "subtype"]].assign(level=level + 0.5)
        zones = [(0, 0.47, "PMS-Low"), (0.47, 0.68, "PMS-Int"), (0.68, 1, "PMS-High")]
        marks = {
            "markArea": {"silent": True, "data": [
                [{"xAxis": a, "name": lab, "itemStyle": {"color": COLORS[lab], "opacity": 0.07},
                  "label": {"position": "top", "color": COLORS[lab], "fontWeight": 500}}, {"xAxis": b}]
                for a, b, lab in zones]},
            "markLine": {"symbol": "none", "silent": True, "label": {"formatter": "{c}", "position": "end"},
                         "lineStyle": {"color": "#78909C", "type": "dashed"},
                         "data": [{"xAxis": 0.47}, {"xAxis": 0.68}]},
        }
        st.echarts_chart(
            {
                "legend": {"top": 0},
                "tooltip": {"trigger": "item"},
                "grid": {"left": 20, "right": 20, "top": 58, "bottom": 48},
                "dataset": [{"source": dots}]
                + [{"transform": {"type": "filter", "config": {"dimension": "subtype", "=": lab}}} for lab in ORDER],
                "xAxis": {"type": "value", "min": 0, "max": 1, "splitLine": {"show": False},
                          "name": "TransMeth score (probability of PMS-High)", "nameLocation": "middle", "nameGap": 30},
                "yAxis": {"type": "value", "min": 0, "max": n_levels, "show": False},
                "series": [{"type": "scatter", "name": lab, "datasetIndex": i + 1, "symbolSize": max(2.0, d - 1.2),
                            "encode": {"x": "score", "y": "level", "tooltip": ["sample", "score"]},
                            "itemStyle": {"color": COLORS[lab], "opacity": 0.9},
                            **(marks if i == 0 else {})}
                           for i, lab in enumerate(ORDER)],
            },
            height=int(58 + 48 + 12 + max(90, n_levels * d)), key="score_chart",
            alt=f"TransMeth score of each tumor with the 0.47 and 0.68 cut-offs: {summary}",
        )
        st.caption("Dashed lines are the cut-offs: below 0.47 PMS-Low, from 0.68 PMS-High, PMS-Int in between. "
                   "Hover a tumor to see its score.")
    else:
        st.subheader("Classifier probabilities")
        st.echarts_chart(
            {
                "legend": {"top": 0},
                "tooltip": {"trigger": "item"},
                "grid": {"left": 50, "right": 20, "top": 40, "bottom": 48},
                "dataset": [{"source": table[["sample", "P_High", "P_Low", "subtype"]]}]
                + [{"transform": {"type": "filter", "config": {"dimension": "subtype", "=": lab}}} for lab in ORDER],
                "xAxis": {"type": "value", "min": 0, "max": 1, "name": "P(PMS-High)", "nameLocation": "middle",
                          "nameGap": 30},
                "yAxis": {"type": "value", "min": 0, "max": 1, "name": "P(PMS-Low)"},
                "series": [{"type": "scatter", "name": lab, "datasetIndex": i + 1, "symbolSize": 11, "clip": False,
                            "encode": {"x": "P_High", "y": "P_Low", "tooltip": ["sample", "P_High", "P_Low"]},
                            "itemStyle": {"color": COLORS[lab]},
                            **({"markLine": {"symbol": "none", "label": {"show": False},
                                             "lineStyle": {"color": "#78909C"},
                                             "data": [{"xAxis": 0.5}, {"yAxis": 0.5}]}} if i == 0 else {})}
                           for i, lab in enumerate(ORDER)],
            },
            height=340, key="proba_chart",
            alt=f"Probabilities of PMS-High and PMS-Low with the 0.5 thresholds: {summary}",
        )
        st.caption("PMS-High when only P(PMS-High) ≥ 0.5, PMS-Low when only P(PMS-Low) ≥ 0.5, "
                   "PMS-Int when neither is.")

if model == RNA:
    cfg = {"score": st.column_config.ProgressColumn("TransMeth score", min_value=0, max_value=1, format="%.3f",
                                                    color=COLORS["PMS-High"]),
           "n_pairs_filled": st.column_config.NumberColumn("Gene pairs set to 0",
                                                           help="Pairs with a missing model gene")}
    cols = ["sample", "subtype", "score", "n_pairs_filled"]
else:
    cfg = {"P_High": st.column_config.ProgressColumn("P(PMS-High)", min_value=0, max_value=1, format="%.3f",
                                                     color=COLORS["PMS-High"]),
           "P_Low": st.column_config.ProgressColumn("P(PMS-Low)", min_value=0, max_value=1, format="%.3f",
                                                    color=COLORS["PMS-Low"]),
           "conflict": st.column_config.CheckboxColumn("Both ≥ 0.5")}
    cols = ["sample", "subtype", "P_High", "P_Low", "conflict"]
cfg.update({"sample": st.column_config.TextColumn("Tumor"),
            "subtype": st.column_config.MultiselectColumn("Subtype", options=ORDER,
                                                          color=[COLORS[lab] for lab in ORDER])})
shown = table[cols].assign(subtype=table["subtype"].map(lambda x: [x]))
st.dataframe(shown, hide_index=True, column_config=cfg, key="results_table",
             alt=f"Subtype and score of each tumor: {summary}")

with st.container(horizontal=True):
    st.download_button("Download results", table.to_csv(index=False).encode(), "transmeth_results.csv",
                       "text/csv", icon=":material/download:", key="dl_csv")
    st.download_button("Download quality report", json.dumps(qc, indent=1, default=str).encode(),
                       "transmeth_qc.json", "application/json", icon=":material/description:", key="dl_qc")

# ── quality ─────────────────────────────────────────────────────────────────
st.header("Quality report", icon=":material/fact_check:")
with st.container(border=True):
    ok, info = ":green[:material/check_circle:]", ":gray[:material/info:]"
    lines = []
    if model == RNA:
        b = qc.get("batch_correction", {})
        lines.append(f"{ok} Batch correction applied against {b['reference']}." if b.get("applied")
                     else f"{info} No batch correction: each tumor was scored on its own.")
        lines.append(f"{info} Scale: {qc.get('scale')}.")
        if qc.get("renamed_genes"):
            lines.append(f"{info} Renamed to current gene symbols: "
                         + ", ".join(f"{a} → {c}" for a, c in qc["renamed_genes"].items()) + ".")
        missing = qc.get("missing_model_genes")
        lines.append(f"{WARN} Model genes not found: {', '.join(missing)}." if missing
                     else f"{ok} All model genes found.")
    else:
        if "model_probes_matched" in qc:
            lines.append(f"{info} Model promoter probes found in your data: {qc['model_probes_matched']:.0%}.")
        mark = ok if qc["gene_coverage"] >= tm.qc.MIN_GENE_COVERAGE else WARN
        lines.append(f"{mark} Model genes covered: {qc['gene_coverage']:.0%} (95% or more recommended).")
        mark = ok if qc["pathway_coverage"] >= tm.qc.MIN_PATHWAY_COVERAGE else WARN
        lines.append(f"{mark} Pathways scored: {qc['pathway_coverage']:.0%}.")
    st.markdown("\n\n".join(lines))
for w in res.warnings:
    st.warning(w, icon=":material/warning:")
