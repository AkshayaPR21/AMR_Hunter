import logging
from datetime import datetime

from sqlalchemy import select
from sqlalchemy.orm import Session, selectinload

from app.db.models import AMRGene, Drug, Hit, Job, Sample

log = logging.getLogger(__name__)


# ---------- reference DB ----------
def get_genes_by_ids(session: Session, ids) -> dict[int, AMRGene]:
    stmt = select(AMRGene).options(selectinload(AMRGene.drugs)).where(AMRGene.id.in_([int(i) for i in ids]))
    return {g.id: g for g in session.scalars(stmt)}


def search_genes(session: Session, text="", drug=None, mechanism=None, limit=200):
    stmt = select(AMRGene).options(selectinload(AMRGene.drugs))
    if text:
        stmt = stmt.where(AMRGene.gene_name.ilike(f"%{text}%"))
    if mechanism:
        stmt = stmt.where(AMRGene.mechanism.ilike(f"%{mechanism}%"))
    if drug:
        stmt = stmt.join(AMRGene.drugs).where(Drug.name == drug)
    return list(session.scalars(stmt.limit(limit)))


def list_drugs(session: Session):
    return list(session.scalars(select(Drug).order_by(Drug.name)))


# ---------- results DB ----------
def create_sample(session: Session, name: str, total_length: int, n_contigs: int) -> Sample:
    sample = Sample(name=name, total_length=total_length, n_contigs=n_contigs)
    session.add(sample)
    session.flush()
    return sample


def create_job(session: Session, sample_id: int, min_identity: float, min_coverage: float) -> Job:
    job = Job(sample_id=sample_id, min_identity=min_identity, min_coverage=min_coverage)
    session.add(job)
    session.flush()
    return job


def set_job_status(session: Session, job_id: int, status: str, error: str | None = None):
    job = session.get(Job, job_id)
    job.status = status
    job.error = error
    if status in ("done", "failed"):
        job.finished_at = datetime.utcnow()


def add_hits(session: Session, job_id: int, rows: list[dict]):
    session.add_all([Hit(job_id=job_id, **r) for r in rows])


def get_job(session: Session, job_id: int) -> Job | None:
    return session.get(Job, job_id)


def list_jobs(session: Session, limit=100):
    return list(session.scalars(select(Job).order_by(Job.id.desc()).limit(limit)))


def get_hits(session: Session, job_id: int):
    stmt = select(Hit).where(Hit.job_id == job_id).order_by(Hit.contig, Hit.query_start)
    return list(session.scalars(stmt))


def delete_job(session: Session, job_id: int):
    job = session.get(Job, job_id)
    if job:
        session.delete(job)