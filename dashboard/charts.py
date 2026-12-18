import numpy as np
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go

# Mid-tone colours that stay readable on both Streamlit's light and dark themes
PALETTE = ["#3B82F6", "#10B981", "#F59E0B", "#EF4444", "#8B5CF6",
           "#EC4899", "#14B8A6", "#F97316", "#6366F1", "#84CC16"]
ACCENT = "#3B82F6"
MUTED = "#94A3B8"
MECH_COLORS = {
    "efflux": "#3B82F6", "inactivation": "#EF4444", "target alteration": "#10B981",
    "target replacement": "#F59E0B", "target protection": "#8B5CF6",
    "reduced permeability to antibiotic": "#EC4899", "unknown": "#94A3B8",
}
ORIGIN_COLORS = {"acquired": "#EF4444", "review": "#F59E0B", "intrinsic": "#94A3B8"}
STATUS_COLORS = {"done": "#10B981", "failed": "#EF4444", "running": "#F59E0B", "pending": "#94A3B8"}
DRUG_NAMES = {
    "disinfecting agents and antiseptics": "disinfectants & antiseptics",
    "ribosomally synthesized and post-translationally modified peptide antibiotics": "RiPP peptides",
    "nonribosomal peptide antibiotics": "nonribosomal peptides",
    "lasso peptide antibiotics": "lasso peptides",
    "penicillin beta-lactam": "penicillin β-lactam",
}


# ---------- helpers ----------
def short_drug(name: str) -> str:
    n = name.strip()
    if n in DRUG_NAMES:
        return DRUG_NAMES[n]
    for suffix in (" antibiotics", " antibiotic"):
        if n.endswith(suffix):
            return n[: -len(suffix)]
    return n


def short_mech(m) -> str:
    if not isinstance(m, str) or not m.strip():
        return "unknown"
    return "; ".join(p.strip().removeprefix("antibiotic ") for p in m.split(";"))


def short_family(f) -> str:
    if not isinstance(f, str) or not f.strip():
        return "unclassified"
    first = f.split(";")[0].strip()
    return first if len(first) <= 38 else first[:36] + "…"


def mech_color(m: str) -> str:
    return MECH_COLORS.get(m) or PALETTE[sum(map(ord, m)) % len(PALETTE)]


def rgba(hex_color: str, alpha: float) -> str:
    h = hex_color.lstrip("#")
    r, g, b = (int(h[i:i + 2], 16) for i in (0, 2, 4))
    return f"rgba({r},{g},{b},{alpha})"


def prep(df: pd.DataFrame) -> pd.DataFrame:
    d = df.copy()
    d["mech"] = d["mechanism"].map(short_mech)
    d["family"] = d["gene_family"].map(short_family)
    return d


def cmap(d: pd.DataFrame) -> dict:
    return {m: mech_color(m) for m in d["mech"].unique()}


def explode_drugs(df: pd.DataFrame) -> pd.DataFrame:
    d = df.assign(drug=df["drugs"].fillna("").str.split("; ")).explode("drug")
    d = d[d["drug"].str.strip() != ""].reset_index(drop=True)
    d["drug_short"] = d["drug"].map(short_drug)
    return d


# ---------- single-sample charts ----------
def mechanism_donut(df):
    d = prep(df)
    counts = d["mech"].value_counts()
    fig = go.Figure(go.Pie(
        labels=counts.index, values=counts.values, hole=0.6, sort=False,
        marker=dict(colors=[mech_color(m) for m in counts.index], line=dict(width=2, color="rgba(0,0,0,0)")),
        textinfo="label+value", textposition="outside",
        hovertemplate="%{label}: %{value} genes (%{percent})<extra></extra>"))
    fig.add_annotation(text=f"<b>{len(d)}</b><br>genes", showarrow=False, font=dict(size=22))
    fig.update_layout(title="Resistance mechanisms", showlegend=False, height=420,
                      margin=dict(t=60, b=30, l=30, r=30))
    return fig


def drug_class_bar(df):
    d = explode_drugs(df)
    counts = (d.groupby("drug_short")["gene_name"].nunique()
              .reset_index(name="genes").sort_values("genes"))
    fig = go.Figure(go.Bar(
        x=counts["genes"], y=counts["drug_short"], orientation="h",
        marker=dict(color=counts["genes"], colorscale=[[0, "#93C5FD"], [1, "#1D4ED8"]]),
        text=counts["genes"], textposition="outside", cliponaxis=False,
        hovertemplate="%{y}: %{x} genes<extra></extra>"))
    fig.update_layout(title="Genes per drug class", xaxis_title=None, yaxis_title=None,
                      height=max(340, 26 * len(counts) + 120), margin=dict(l=10, r=30, t=60, b=20))
    fig.update_yaxes(automargin=True)
    return fig


def gene_drug_dots(df):
    d = explode_drugs(prep(df))
    cm = cmap(d)
    genes = d.drop_duplicates("gene_name").sort_values(["mech", "gene_name"])["gene_name"].tolist()
    drugs = (d.groupby("drug_short")["gene_name"].nunique()
             .sort_values(ascending=False).index.tolist())
    fig = px.scatter(d, x="drug_short", y="gene_name", color="mech", color_discrete_map=cm,
                     category_orders={"drug_short": drugs, "gene_name": genes[::-1]},
                     hover_data={"drug": True, "family": True, "drug_short": False, "mech": False},
                     title="Which gene confers resistance to which drug class")
    fig.update_traces(marker=dict(size=14, line=dict(width=1, color="rgba(255,255,255,0.7)")))
    fig.update_xaxes(title=None, tickangle=-45, tickmode="array", tickvals=drugs, ticktext=drugs)
    fig.update_yaxes(title=None, tickmode="array", tickvals=genes, ticktext=genes)
    fig.update_layout(legend_title="Mechanism", height=max(480, 24 * len(genes) + 230),
                      margin=dict(b=150, t=60))
    return fig


def mechanism_sankey(df):
    d = explode_drugs(prep(df))
    flows = d.groupby(["mech", "drug_short"]).size().reset_index(name="n")
    mechs = list(flows["mech"].unique())
    drugs = flows.groupby("drug_short")["n"].sum().sort_values(ascending=False).index.tolist()
    mi = {m: i for i, m in enumerate(mechs)}
    di = {x: len(mechs) + i for i, x in enumerate(drugs)}
    colors = [mech_color(m) for m in mechs] + [MUTED] * len(drugs)
    fig = go.Figure(go.Sankey(
        node=dict(label=mechs + drugs, color=colors, pad=14, thickness=16),
        link=dict(source=[mi[m] for m in flows["mech"]], target=[di[x] for x in flows["drug_short"]],
                  value=flows["n"].tolist(),
                  color=[rgba(mech_color(m), 0.45) for m in flows["mech"]])))
    fig.update_layout(title="From resistance mechanism to drug class", height=max(440, 26 * len(drugs)))
    return fig


def family_treemap(df):
    d = prep(df)
    cm = cmap(d)
    cm["(?)"] = "rgba(0,0,0,0)"
    fig = px.treemap(d, path=["mech", "family", "gene_name"], color="mech", color_discrete_map=cm,
                     title="Gene families (size = number of genes)")
    fig.update_traces(root_color="rgba(0,0,0,0)")
    fig.update_layout(height=540, margin=dict(t=60, l=10, r=10, b=10))
    return fig


def _circular_map(d, total):
    cm = cmap(d)
    d = d.assign(theta=(d["query_start"] + d["query_end"]) / 2 / total * 360,
                 r=np.where(d["strand"] == "+", 1.07, 0.93))
    fig = go.Figure()
    fig.add_trace(go.Scatterpolar(theta=np.linspace(0, 360, 361), r=[1.0] * 361, mode="lines",
                                  line=dict(color=MUTED, width=2), hoverinfo="skip", showlegend=False))
    for mech, g in d.groupby("mech"):
        fig.add_trace(go.Scatterpolar(
            theta=g["theta"], r=g["r"], mode="markers", name=mech, text=g["gene_name"],
            customdata=g[["query_start", "query_end", "identity", "strand"]].values,
            marker=dict(size=12, color=cm[mech], line=dict(width=1, color="rgba(255,255,255,0.8)")),
            hovertemplate="<b>%{text}</b><br>%{customdata[0]:,} - %{customdata[1]:,} (%{customdata[3]})"
                          "<br>%{customdata[2]:.1f}% identity<extra></extra>"))
    ticks = list(np.arange(0, 360, 45))
    fig.update_layout(
        title=f"Genome map: {total / 1e6:.2f} Mb, {len(d)} genes (outer ring = + strand, inner = - strand)",
        legend_title="Mechanism", height=640,
        polar=dict(bgcolor="rgba(0,0,0,0)", radialaxis=dict(visible=False, range=[0.6, 1.2]),
                   angularaxis=dict(direction="clockwise", rotation=90, tickmode="array", tickvals=ticks,
                                    ticktext=[f"{total * t / 360 / 1e6:.1f} Mb" for t in ticks])))
    return fig


def _linear_map(d):
    cm = cmap(d)
    top = d["contig"].value_counts().head(25).index
    d = d[d["contig"].isin(top)].copy()
    d["mid_mb"] = (d["query_start"] + d["query_end"]) / 2 / 1e6
    fig = px.scatter(d, x="mid_mb", y="contig", color="mech", color_discrete_map=cm, hover_name="gene_name",
                     hover_data={"query_start": True, "query_end": True, "strand": True,
                                 "identity": ":.1f", "mid_mb": False, "mech": False},
                     title="Hit positions per contig")
    fig.update_traces(marker=dict(size=13, symbol="diamond"))
    fig.update_layout(xaxis_title="Position (Mb)", yaxis_title=None, legend_title="Mechanism",
                      height=min(900, 180 + 40 * d["contig"].nunique()))
    return fig


def genome_map(df, total_length=None, n_contigs=None):
    d = prep(df)
    if n_contigs == 1 and total_length and d["contig"].nunique() == 1:
        return _circular_map(d, int(total_length))
    return _linear_map(d)


def alignment_view(h: dict):
    color = mech_color(short_mech(h.get("mechanism")))
    fig = go.Figure()
    fig.add_shape(type="rect", x0=0, x1=h["gene_length"], y0=0, y1=1,
                  line=dict(color=MUTED), fillcolor="rgba(148,163,184,0.25)")
    fig.add_shape(type="rect", x0=h["gene_start"] - 1, x1=h["gene_end"], y0=0, y1=1,
                  line=dict(width=0), fillcolor=color)
    fig.update_xaxes(range=[0, h["gene_length"]], title="Position on reference gene (bp)")
    fig.update_yaxes(visible=False, range=[-0.3, 1.3])
    fig.update_layout(
        height=180, margin=dict(t=60, b=45),
        title=f"{h['gene_name']}: aligned {h['gene_start']}-{h['gene_end']} of "
              f"{h['gene_length']} bp ({h['identity']:.1f}% identity)")
    return fig


def identity_vs_coverage(df, min_identity, min_coverage):
    d = prep(df)
    fig = px.scatter(d, x="coverage", y="identity", color="mech", size="bitscore", size_max=22,
                     color_discrete_map=cmap(d), hover_name="gene_name", title="Hit quality (bubble = bit score)")
    fig.add_hline(y=min_identity, line_dash="dash", line_color=MUTED, annotation_text="min identity")
    fig.add_vline(x=min_coverage, line_dash="dash", line_color=MUTED, annotation_text="min coverage")
    fig.update_layout(xaxis_title="Coverage of reference gene (%)", yaxis_title="Identity (%)",
                      legend_title="Mechanism", height=460)
    return fig


def coverage_bars(df):
    d = prep(df).sort_values("coverage").tail(40)
    fig = go.Figure()
    fig.add_bar(y=d["gene_name"], x=d["coverage"], orientation="h", name="covered",
                marker_color=[mech_color(m) for m in d["mech"]],
                hovertemplate="%{y}: %{x:.0f}% covered<extra></extra>")
    fig.add_bar(y=d["gene_name"], x=100 - d["coverage"], orientation="h", name="missing",
                marker_color="rgba(148,163,184,0.35)", hovertemplate="%{x:.0f}% missing<extra></extra>")
    fig.update_layout(barmode="stack", title="How much of each reference gene was found", showlegend=False,
                      xaxis_title="% of reference gene", yaxis_title=None,
                      height=max(340, 22 * len(d) + 120))
    fig.update_yaxes(automargin=True)
    return fig


# ---------- multi-sample / history / explorer ----------
def presence_heatmap(ct: pd.DataFrame):
    genes, samples = list(ct.index), list(ct.columns)
    fig = go.Figure(go.Heatmap(
        z=ct.values, x=samples, y=genes, xgap=3, ygap=3, showscale=False,
        colorscale=[[0, "rgba(148,163,184,0.18)"], [1, ACCENT]],
        hovertemplate="%{y} in %{x}: %{z}<extra></extra>"))
    fig.update_yaxes(autorange="reversed", tickmode="array", tickvals=genes, ticktext=genes)
    fig.update_xaxes(side="top", tickangle=-20)
    fig.update_layout(title="Gene presence (coloured) / absence", height=max(420, 22 * len(genes) + 140),
                      margin=dict(t=110))
    return fig


def similarity_heatmap(sim: pd.DataFrame):
    labels = list(sim.columns)
    fig = go.Figure(go.Heatmap(
        z=sim.values, x=labels, y=labels, zmin=0, zmax=1, xgap=3, ygap=3,
        colorscale=[[0, "#E0F2FE"], [1, "#1D4ED8"]], text=np.round(sim.values, 2), texttemplate="%{text}",
        hovertemplate="%{y} vs %{x}: %{z:.2f}<extra></extra>"))
    fig.update_yaxes(autorange="reversed")
    fig.update_layout(title="Similarity of AMR gene content (Jaccard)", height=max(380, 80 * len(labels)))
    return fig


def drug_grouped_bar(long: pd.DataFrame):
    d = long.assign(drug=long["drug"].map(short_drug))
    fig = px.bar(d, x="drug", y="genes", color="sample", barmode="group",
                 color_discrete_sequence=PALETTE, title="Genes per drug class, by sample")
    fig.update_layout(xaxis_title=None, yaxis_title="Genes", height=480, legend_title="Sample")
    fig.update_xaxes(tickangle=-35)
    return fig


def jobs_bar(jobs: pd.DataFrame):
    d = jobs.assign(label="#" + jobs["id"].astype(str) + " " + jobs["sample_name"])
    fig = px.bar(d, x="label", y="n_hits", color="status", color_discrete_map=STATUS_COLORS,
                 title="AMR genes found per analysis")
    fig.update_layout(xaxis_title=None, yaxis_title="Genes", height=380, legend_title="Status")
    return fig


def count_bar(df, x, y, title, height=None):
    d = df.sort_values(x)
    fig = go.Figure(go.Bar(x=d[x], y=d[y], orientation="h", marker_color=ACCENT,
                           text=d[x], textposition="outside", cliponaxis=False))
    fig.update_layout(title=title, xaxis_title=None, yaxis_title=None,
                      height=height or max(320, 28 * len(d) + 100), margin=dict(r=30))
    fig.update_yaxes(automargin=True)
    return fig

def drug_origin_bar(df):
    d = explode_drugs(df)
    counts = d.groupby(["drug_short", "origin"])["gene_name"].nunique().reset_index(name="genes")
    order = counts.groupby("drug_short")["genes"].sum().sort_values().index.tolist()
    fig = px.bar(counts, x="genes", y="drug_short", color="origin", orientation="h",
                 color_discrete_map=ORIGIN_COLORS,
                 category_orders={"drug_short": order, "origin": ["acquired", "review", "intrinsic"]},
                 title="Genes per drug class, by origin")
    fig.update_layout(xaxis_title="Genes", yaxis_title=None, legend_title="Origin",
                      height=max(340, 26 * len(order) + 140))
    fig.update_yaxes(automargin=True)
    return fig