import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import numpy as np
import pandas as pd
import streamlit as st

import api_client as api
import charts

st.set_page_config(page_title="Compare", layout="wide")
st.title("Compare samples")
st.caption("Which AMR genes are shared between isolates, and which are unique to one?")


@st.cache_data(ttl=60)
def load_hits(job_id: int) -> pd.DataFrame:
    return pd.DataFrame(api.get_results(job_id)["hits"])


def order_samples(ct: pd.DataFrame) -> list:
    if ct.shape[1] < 3:
        return list(ct.columns)
    try:
        from scipy.cluster.hierarchy import leaves_list, linkage
        z = linkage(ct.T.values.astype(bool), method="average", metric="jaccard")
        return [ct.columns[i] for i in leaves_list(z)]
    except Exception:
        return list(ct.columns)


try:
    jobs = [j for j in api.list_jobs(500) if j["status"] == "done" and j["n_hits"] > 0]
except Exception:
    st.error("Backend not reachable. Start it with:  uvicorn app.api.main:app --reload")
    st.stop()

labels = {j["id"]: f"{j['sample_name']} (job {j['id']})" for j in jobs}
sel = st.multiselect("Choose two or more analyses", list(labels), format_func=labels.get)
if len(sel) < 2:
    st.info("Select at least two completed analyses. Upload more genomes on the main page to compare them.")
    st.stop()

all_hits = pd.concat([load_hits(j).assign(sample=labels[j]) for j in sel], ignore_index=True)
if st.checkbox("Only acquired resistance genes (hide intrinsic efflux and regulators)"):
    all_hits = all_hits[all_hits["origin"] == "acquired"]
    if all_hits.empty:
        st.info("None of the selected analyses contain acquired resistance genes.")
        st.stop()
ct = pd.crosstab(all_hits["gene_name"], all_hits["sample"]).clip(upper=1)
ct = ct[order_samples(ct)]
ct = ct.loc[ct.sum(axis=1).sort_values(ascending=False).index]

n = ct.shape[1]
prevalence = ct.sum(axis=1)
c1, c2, c3, c4 = st.columns(4)
c1.metric("Distinct genes", len(ct))
c2.metric("Shared by all", int((prevalence == n).sum()))
c3.metric("Variable", int(((prevalence > 1) & (prevalence < n)).sum()))
c4.metric("Unique to one sample", int((prevalence == 1).sum()) if n > 1 else 0)

t1, t2, t3, t4 = st.tabs(["Presence / absence", "Drug classes", "Similarity", "Differences"])
with t1:
    st.plotly_chart(charts.presence_heatmap(ct))
with t2:
    d = charts.explode_drugs(all_hits)
    long = d.groupby(["sample", "drug"])["gene_name"].nunique().reset_index(name="genes")
    st.plotly_chart(charts.drug_grouped_bar(long))
with t3:
    m = ct.T.values.astype(float)
    inter = m @ m.T
    size = m.sum(axis=1)
    union = size[:, None] + size[None, :] - inter
    sim = pd.DataFrame(np.divide(inter, union, out=np.zeros_like(inter), where=union > 0),
                       index=ct.columns, columns=ct.columns)
    st.plotly_chart(charts.similarity_heatmap(sim))
with t4:
    diff = ct[prevalence < n]
    if diff.empty:
        st.success("All samples carry exactly the same AMR genes.")
    else:
        st.caption("Genes missing from at least one sample. ✓ = present.")
        st.dataframe(diff.map(lambda v: "✓" if v else ""))