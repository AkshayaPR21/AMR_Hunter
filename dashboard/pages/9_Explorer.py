import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import pandas as pd
import streamlit as st

import api_client as api
import charts

st.set_page_config(page_title="Explorer", layout="wide")
st.title("AMR database explorer")
st.caption("Browse the reference genes the analyses are matched against.")


@st.cache_data(ttl=300)
def drug_list():
    return api.list_drugs()


@st.cache_data(ttl=300)
def search(q, drug, mech, limit):
    return api.search_genes(q, drug, mech, limit)


try:
    drugs = drug_list()
except Exception:
    st.error("Backend not reachable. Start it with:  uvicorn app.api.main:app --reload")
    st.stop()

with st.sidebar:
    st.header("Search")
    q = st.text_input("Gene name contains")
    drug = st.selectbox("Drug class", ["Any"] + drugs)
    mech = st.text_input("Mechanism contains", help="e.g. efflux, inactivation, target alteration")
    limit = st.slider("Max results", 10, 500, 200)

rows = search(q, None if drug == "Any" else drug, mech or None, limit)
if not rows:
    st.warning("No genes match your search.")
    st.stop()

df = pd.DataFrame(rows)
df["drugs_text"] = df["drugs"].apply(lambda d: "; ".join(d))

c1, c2, c3 = st.columns(3)
c1.metric("Genes shown", len(df))
c2.metric("Gene families", df["gene_family"].fillna("unknown").nunique())
c3.metric("Drug classes", len({d for ds in df["drugs"] for d in ds}))

st.dataframe(df[["gene_name", "gene_family", "mechanism", "drugs_text", "length", "aro_accession"]],
             hide_index=True)

t1, t2, t3 = st.tabs(["Gene details", "By mechanism", "By drug class"])
with t1:
    labels = {int(r.id): f"{r.gene_name} ({r.aro_accession})" for r in df.itertuples()}
    gid = st.selectbox("Gene", list(labels), format_func=labels.get)
    g = df[df["id"] == gid].iloc[0]
    st.markdown(f"### {g['gene_name']}")
    st.write(f"**ARO accession:** {g['aro_accession']}  \n**Length:** {g['length']} bp  \n"
             f"**Family:** {g['gene_family']}  \n**Mechanism:** {g['mechanism']}")
    st.write("**Resists:** " + (", ".join(g["drugs"]) if g["drugs"] else "not annotated"))
with t2:
    mech_counts = (df["mechanism"].fillna("unknown").str.split(";").explode().str.strip()
                   .value_counts().rename_axis("mechanism").reset_index(name="genes"))
    st.plotly_chart(charts.count_bar(mech_counts, "genes", "mechanism", "Genes per mechanism"))
with t3:
    dc = (pd.Series([d for ds in df["drugs"] for d in ds]).value_counts()
          .rename_axis("drug").reset_index(name="genes"))
    st.plotly_chart(charts.count_bar(dc, "genes", "drug", "Genes per drug class"))