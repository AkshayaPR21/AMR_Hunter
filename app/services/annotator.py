import pandas as pd
from sqlalchemy.orm import Session

from app.db.crud import get_genes_by_ids

OUT_COLS = ["gene_id", "gene_name", "gene_family", "mechanism", "drugs", "contig",
            "query_start", "query_end", "gene_start", "gene_end", "gene_length",
            "strand", "identity", "coverage", "evalue", "bitscore"]


def annotate(df: pd.DataFrame, ref_session: Session) -> pd.DataFrame:
    if df.empty:
        return pd.DataFrame(columns=OUT_COLS)

    genes = get_genes_by_ids(ref_session, [int(i) for i in df["gene_id"].unique()])
    out = df.rename(columns={"qseqid": "contig", "qstart": "query_start", "qend": "query_end",
                             "pident": "identity", "slen": "gene_length"}).copy()
    out["gene_name"] = out["gene_id"].map(lambda i: genes[i].gene_name.removeprefix("Escherichia coli "))
    out["gene_family"] = out["gene_id"].map(lambda i: genes[i].gene_family)
    out["mechanism"] = out["gene_id"].map(lambda i: genes[i].mechanism)
    out["drugs"] = out["gene_id"].map(lambda i: "; ".join(sorted(d.name for d in genes[i].drugs)))
    return out[OUT_COLS]