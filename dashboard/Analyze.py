import sys
import time
from pathlib import Path

import streamlit as st

st.set_page_config(page_title="AMR Detector", layout="wide")
sys.path.insert(0, str(Path(__file__).resolve().parent))

import pandas as pd

import api_client as api
import charts

st.title("AMR Gene Detector")
st.caption("Upload a genome or paste a sequence (FASTA). Everything runs locally against the CARD database.")

try:
    api.health()
except Exception:
    st.error("Backend not reachable. Start it with:  uvicorn app.api.main:app --reload")
    st.stop()

# ---------- sidebar: thresholds ----------
with st.sidebar:
    st.header("Search thresholds")
    identity = st.slider("Min % identity", 70, 100, 90)
    coverage = st.slider("Min % coverage", 30, 100, 60)

# ---------- input form ----------
with st.form("analyze"):
    name = st.text_input("Sample name (used when uploading a single file)", "my_sample")
    ups = st.file_uploader("FASTA file(s): .fa .fasta .fna .gz, any extension",
                           accept_multiple_files=True)
    seq = st.text_area("...or paste a nucleotide sequence", height=120)
    run = st.form_submit_button("Run analysis")

if run:
    new = []
    try:
        if ups:
            for up in ups:
                nm = name if (len(ups) == 1 and name.strip()) else Path(up.name).name.split(".")[0]
                new.append(api.submit(nm, identity, coverage,
                                      file_bytes=up.getvalue(), filename=up.name))
        elif seq.strip():
            new.append(api.submit(name, identity, coverage, sequence=seq))
        else:
            st.warning("Upload a file or paste a sequence first.")
    except api.ApiError as e:
        st.error(str(e))
    if new:
        old = st.session_state.get("jobs", [])
        st.session_state["jobs"] = [{"id": j["id"], "name": j["sample_name"]} for j in new] + old
        st.session_state["job_id"] = new[0]["id"]
        st.toast(f"{len(new)} analysis job(s) submitted")

jobs = st.session_state.get("jobs", [])
if not jobs:
    st.stop()
labels = {j["id"]: f"{j['name']} (job {j['id']})" for j in jobs}
job_id = st.selectbox("Show results for", list(labels), format_func=labels.get, key="job_id")

# ---------- job status (polls until finished) ----------
job = api.get_job(job_id)
if job["status"] in ("pending", "running"):
    st.info(f"Job {job_id} ({job['sample_name']}): {job['status']}...")
    time.sleep(1.5)
    st.rerun()
if job["status"] == "failed":
    st.error(f"Job {job_id} failed: {job['error']}")
    st.stop()

res = api.get_results(job_id)
df = pd.DataFrame(res["hits"])
st.subheader(f"Results: {job['sample_name']} (job {job_id})")
if df.empty:
    st.success("No AMR genes passed the thresholds.")
    st.stop()

pheno = api.get_phenotype(job_id)
summary = pheno["summary"]
if summary["n_acquired"] == 0:
    st.success(summary["headline"])
elif summary["mdr"]:
    st.error(summary["headline"])
else:
    st.warning(summary["headline"])

# ---------- dynamic filters ----------
all_drugs = sorted(charts.explode_drugs(df)["drug"].unique())
all_mech = sorted(df["mechanism"].fillna("unknown").unique())
with st.sidebar:
    st.header("Filter results")
    drugs_sel = st.multiselect("Drug class", all_drugs)
    mech_sel = st.multiselect("Mechanism", all_mech)
    origin_sel = st.multiselect("Origin", ["acquired", "intrinsic", "review"],
                                help="acquired = mobile resistance genes; intrinsic = normal E. coli efflux/regulators")
    min_id_view = st.slider("Show identity ≥", 70, 100, 70)

view = df.copy()
view["mechanism"] = view["mechanism"].fillna("unknown")
if drugs_sel:
    view = view[view["drugs"].fillna("").apply(lambda s: any(d in s.split("; ") for d in drugs_sel))]
if mech_sel:
    view = view[view["mechanism"].isin(mech_sel)]
if origin_sel:
    view = view[view["origin"].isin(origin_sel)]
view = view[view["identity"] >= min_id_view]
if view.empty:
    st.warning("No hits match the current filters.")
    st.stop()

c1, c2, c3, c4 = st.columns(4)
c1.metric("Genes detected", len(view))
c2.metric("Acquired genes", int((view["origin"] == "acquired").sum()))
c3.metric("Intrinsic / other", int((view["origin"] != "acquired").sum()))
c4.metric("Genome size", f"{job['total_length'] / 1e6:.2f} Mb" if job.get("total_length") else "n/a")

show_cols = ["gene_name", "origin", "gene_family", "mechanism", "drugs", "identity", "coverage",
             "contig", "query_start", "query_end", "gene_start", "gene_end", "gene_length", "strand"]
st.dataframe(view[show_cols].round({"identity": 1, "coverage": 0}), hide_index=True)
st.download_button("Download CSV", view[show_cols].to_csv(index=False),
                   file_name=f"{job['sample_name']}_amr_hits.csv", mime="text/csv")

# ---------- charts ----------
tabs = st.tabs(["Resistance profile", "Overview", "Genome map", "Gene × drug", "Mechanism flow", "Families", "Gene detail", "Quality"])
with tabs[0]:
    st.caption("Predictions come from gene presence only. They are an estimate, not a laboratory susceptibility test.")
    if pheno["predictions"]:
        pred = pd.DataFrame(pheno["predictions"])
        pred["acquired_genes"] = pred["acquired_genes"].apply(", ".join)
        pred["other_genes"] = pred["other_genes"].apply(", ".join)
        st.dataframe(pred.rename(columns={"drug_class": "Drug class", "call": "Prediction", "confidence": "Confidence",
                                          "acquired_genes": "Acquired genes", "other_genes": "Intrinsic / other genes"}),
                     hide_index=True)
    st.plotly_chart(charts.drug_origin_bar(view))
with tabs[1]:
    a, b = st.columns(2)
    a.plotly_chart(charts.mechanism_donut(view))
    b.plotly_chart(charts.drug_class_bar(view))
with tabs[2]:
    st.plotly_chart(charts.genome_map(view, job.get("total_length"), job.get("n_contigs")))
with tabs[3]:
    st.plotly_chart(charts.gene_drug_dots(view))
with tabs[4]:
    st.plotly_chart(charts.mechanism_sankey(view))
with tabs[5]:
    st.plotly_chart(charts.family_treemap(view))
with tabs[6]:
    choice = st.selectbox("Gene", view["gene_name"].tolist())
    row = view[view["gene_name"] == choice].iloc[0].to_dict()
    st.plotly_chart(charts.alignment_view(row))
    st.write(f"**Family:** {row['gene_family']}  \n**Mechanism:** {row['mechanism']}  \n"
             f"**Resists:** {row['drugs']}  \n**Location on sequence:** {row['contig']}: "
             f"{row['query_start']}-{row['query_end']} ({row['strand']} strand)")
with tabs[7]:
    a, b = st.columns(2)
    a.plotly_chart(charts.identity_vs_coverage(view, job["min_identity"], job["min_coverage"]))
    b.plotly_chart(charts.coverage_bars(view))