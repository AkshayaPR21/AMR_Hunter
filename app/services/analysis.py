import logging
from pathlib import Path

from Bio import SeqIO

from app.db import crud
from app.db.database import RefSession, ResultSession, session_scope
from app.services.annotator import annotate
from app.services.blast_runner import run_blast

log = logging.getLogger(__name__)
NUC = set("ACGTUNRYKMSWBDHV")


def fasta_stats(path: Path) -> tuple[int, int]:
    n = total = 0
    try:
        for rec in SeqIO.parse(path, "fasta"):
            if not set(str(rec.seq).upper()) <= NUC:
                raise ValueError(f"Record '{rec.id}' is not a nucleotide sequence")
            n += 1
            total += len(rec.seq)
    except UnicodeDecodeError:
        raise ValueError("Not a text FASTA file")
    if n == 0:
        raise ValueError("No FASTA records found in input")
    return n, total


def create_job_record(fasta: Path, sample_name: str, min_identity=90.0, min_coverage=60.0) -> int:
    n_contigs, total = fasta_stats(fasta)          # raises ValueError on bad input
    with session_scope(ResultSession) as s:
        sample = crud.create_sample(s, sample_name, total, n_contigs)
        job = crud.create_job(s, sample.id, min_identity, min_coverage)
        return job.id


def execute_job(job_id: int, fasta: Path, min_identity=90.0, min_coverage=60.0) -> None:
    try:
        with session_scope(ResultSession) as s:
            crud.set_job_status(s, job_id, "running")
        hits = run_blast(fasta, min_identity, min_coverage)
        with session_scope(RefSession) as rs:
            annotated = annotate(hits, rs)
        with session_scope(ResultSession) as s:
            crud.add_hits(s, job_id, annotated.to_dict("records"))
            crud.set_job_status(s, job_id, "done")
        log.info("Job %d done: %d hits", job_id, len(annotated))
    except Exception as exc:
        log.exception("Job %d failed", job_id)
        with session_scope(ResultSession) as s:
            crud.set_job_status(s, job_id, "failed", str(exc)[:500])
        raise


def run_analysis(fasta: Path, sample_name: str, min_identity=90.0, min_coverage=60.0) -> int:
    job_id = create_job_record(fasta, sample_name, min_identity, min_coverage)
    execute_job(job_id, fasta, min_identity, min_coverage)
    return job_id


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("fasta")
    p.add_argument("--name")
    p.add_argument("--identity", type=float, default=90.0)
    p.add_argument("--coverage", type=float, default=60.0)
    a = p.parse_args()

    jid = run_analysis(Path(a.fasta), a.name or Path(a.fasta).stem, a.identity, a.coverage)
    with session_scope(ResultSession) as s:
        for h in crud.get_hits(s, jid):
            print(h.contig, h.query_start, h.query_end, h.gene_name,
                  f"{h.identity:.1f}%", f"{h.coverage:.0f}%", h.drugs, sep="\t")