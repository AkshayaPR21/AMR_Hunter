import io, logging, subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from app.core.config import BLAST_DB

log = logging.getLogger(__name__)
COLS = "qseqid sseqid pident length qstart qend sstart send evalue bitscore slen"


def run_blast(query: Path, min_identity=90.0, min_coverage=60.0, evalue=1e-10) -> pd.DataFrame:
    cmd = ["blastn", "-query", str(query), "-db", str(BLAST_DB),
           "-outfmt", f"6 {COLS}", "-evalue", str(evalue),
           "-perc_identity", str(min_identity), "-max_target_seqs", "1000", "-num_threads", "4"]
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        log.error("BLAST failed: %s", proc.stderr)
        raise RuntimeError(f"BLAST failed: {proc.stderr[:300]}")
    if not proc.stdout.strip():
        return pd.DataFrame(columns=COLS.split() + ["gene_id", "gene_start", "gene_end", "strand", "coverage"])

    df = pd.read_csv(io.StringIO(proc.stdout), sep="\t", names=COLS.split())
    df["gene_id"] = df["sseqid"].astype(int)
    df["gene_start"] = df[["sstart", "send"]].min(axis=1)    # aligned region on the gene
    df["gene_end"] = df[["sstart", "send"]].max(axis=1)
    df["strand"] = np.where(df["send"] >= df["sstart"], "+", "-")
    df["coverage"] = (df["gene_end"] - df["gene_start"] + 1) / df["slen"] * 100
    df = df[df["coverage"] >= min_coverage]
    return best_per_locus(df)


def _overlap(s1, e1, s2, e2) -> float:
    return max(0, min(e1, e2) - max(s1, s2) + 1) / (e1 - s1 + 1)


def best_per_locus(df: pd.DataFrame, max_overlap=0.5) -> pd.DataFrame:
    """Many gene variants hit the same spot (e.g. all CTX-M alleles); keep the best one."""
    keep = []
    for _, g in df.groupby("qseqid"):
        taken = []
        for row in g.sort_values("bitscore", ascending=False).itertuples():
            s, e = sorted((row.qstart, row.qend))
            if all(_overlap(s, e, a, b) <= max_overlap for a, b in taken):
                taken.append((s, e))
                keep.append(row.Index)
    return df.loc[keep].sort_values(["qseqid", "qstart"]).reset_index(drop=True)
