import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import streamlit as st

import api_client as api
import charts

st.set_page_config(page_title="History", layout="wide")
st.title("History")
st.caption("Every analysis stored in the results database.")

try:
    jobs = api.list_jobs(500)
except Exception:
    st.error("Backend not reachable. Start it with:  uvicorn app.api.main:app --reload")
    st.stop()
if not jobs:
    st.info("No analyses yet. Run one on the main page.")
    st.stop()

df = pd.DataFrame(jobs)
df["started_at"] = pd.to_datetime(df["started_at"]).dt.strftime("%Y-%m-%d %H:%M")

with st.sidebar:
    st.header("Filters")
    statuses = sorted(df["status"].unique())
    status_sel = st.multiselect("Status", statuses, default=statuses)
    text = st.text_input("Sample name contains")
    max_hits = int(df["n_hits"].max())
    min_hits = st.slider("Min genes found", 0, max_hits, 0) if max_hits > 0 else 0

view = df[df["status"].isin(status_sel) & (df["n_hits"] >= min_hits)]
if text:
    view = view[view["sample_name"].str.contains(text, case=False, regex=False)]

c1, c2, c3, c4 = st.columns(4)
c1.metric("Analyses", len(view))
c2.metric("Samples", view["sample_name"].nunique())
c3.metric("Completed", int((view["status"] == "done").sum()))
c4.metric("Failed", int((view["status"] == "failed").sum()))

if view.empty:
    st.warning("No analyses match the filters.")
    st.stop()

cols = ["id", "sample_name", "status", "n_hits", "min_identity", "min_coverage", "started_at"]
st.dataframe(view[cols], hide_index=True)
st.plotly_chart(charts.jobs_bar(view))

st.subheader("Manage an analysis")
labels = {int(r.id): f"{r.sample_name} (job {r.id}, {r.status})" for r in view.itertuples()}
jid = st.selectbox("Analysis", list(labels), format_func=labels.get)
a, b = st.columns(2)
with a:
    if st.button("Open on the Analyze page"):
        row = view[view["id"] == jid].iloc[0]
        known = st.session_state.get("jobs", [])
        if jid not in [j["id"] for j in known]:
            known.insert(0, {"id": int(jid), "name": row["sample_name"]})
        st.session_state["jobs"] = known
        st.session_state["job_id"] = int(jid)
        st.switch_page("Analyze.py")
with b:
    sure = st.checkbox("Confirm deletion")
    if st.button("Delete this analysis", disabled=not sure):
        try:
            api.delete_job(int(jid))
            st.session_state["jobs"] = [j for j in st.session_state.get("jobs", []) if j["id"] != jid]
            st.toast(f"Job {jid} deleted")
            st.rerun()
        except api.ApiError as e:
            st.error(str(e))