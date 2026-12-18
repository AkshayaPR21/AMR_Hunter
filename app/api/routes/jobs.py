import io
import logging
from pathlib import Path

from fastapi import APIRouter, BackgroundTasks, File, Form, HTTPException, UploadFile

from app.api.schemas import HitOut, JobOut, PhenotypeOut, ResultOut
from app.core.config import MAX_UPLOAD_MB
from app.db import crud
from app.db.database import ResultSession, session_scope
from app.services.analysis import create_job_record, execute_job
from app.services.files import FileTooLarge, save_upload
from app.services.phenotype import classify_gene, phenotype_report

log = logging.getLogger(__name__)
router = APIRouter(tags=["analysis"])


def _job_out(job) -> JobOut:
    return JobOut(
        id=job.id, sample_id=job.sample_id, sample_name=job.sample.name, status=job.status,
        min_identity=job.min_identity, min_coverage=job.min_coverage,
        started_at=job.started_at, finished_at=job.finished_at, error=job.error,
        n_hits=len(job.hits), total_length=job.sample.total_length, n_contigs=job.sample.n_contigs,
    )


def _run_in_background(job_id: int, path: Path, identity: float, coverage: float):
    try:
        execute_job(job_id, path, identity, coverage)
    except Exception:
        pass   # already logged, and the job is stored as "failed"


@router.post("/analyze", response_model=JobOut, status_code=202)
def analyze(
    background: BackgroundTasks,
    file: UploadFile | None = File(None),
    sequence: str | None = Form(None),
    name: str | None = Form(None),
    min_identity: float = Form(90.0, ge=50, le=100),
    min_coverage: float = Form(60.0, ge=10, le=100),
):
    if file is None and not (sequence and sequence.strip()):
        raise HTTPException(400, "Provide a FASTA file or paste a sequence")

    max_bytes = MAX_UPLOAD_MB * 1024 * 1024
    path = None
    try:
        if file is not None:
            path = save_upload(file.file, max_bytes)
            sample_name = name or Path(file.filename or "upload").name.split(".")[0]
        else:
            text = sequence.strip()
            if not text.startswith(">"):
                text = ">pasted_sequence\n" + text
            path = save_upload(io.BytesIO(text.encode()), max_bytes)
            sample_name = name or "pasted_sequence"
        job_id = create_job_record(path, sample_name, min_identity, min_coverage)
    except FileTooLarge as exc:
        raise HTTPException(413, str(exc))
    except ValueError as exc:
        if path:
            path.unlink(missing_ok=True)
        raise HTTPException(400, str(exc))

    background.add_task(_run_in_background, job_id, path, min_identity, min_coverage)
    with session_scope(ResultSession) as s:
        return _job_out(crud.get_job(s, job_id))


@router.get("/jobs", response_model=list[JobOut])
def list_jobs(limit: int = 100):
    with session_scope(ResultSession) as s:
        return [_job_out(j) for j in crud.list_jobs(s, limit)]


@router.get("/jobs/{job_id}", response_model=JobOut)
def get_job(job_id: int):
    with session_scope(ResultSession) as s:
        job = crud.get_job(s, job_id)
        if not job:
            raise HTTPException(404, "Job not found")
        return _job_out(job)


@router.get("/jobs/{job_id}/results", response_model=ResultOut)
def get_results(job_id: int):
    with session_scope(ResultSession) as s:
        job = crud.get_job(s, job_id)
        if not job:
            raise HTTPException(404, "Job not found")
        hits = [HitOut.model_validate(h) for h in crud.get_hits(s, job_id)]
        for h in hits:
            h.origin = classify_gene(h.gene_name, h.mechanism, h.gene_family)
        return ResultOut(job=_job_out(job), hits=hits)


@router.get("/jobs/{job_id}/phenotype", response_model=PhenotypeOut)
def get_phenotype(job_id: int):
    with session_scope(ResultSession) as s:
        job = crud.get_job(s, job_id)
        if not job:
            raise HTTPException(404, "Job not found")
        rows = [HitOut.model_validate(h).model_dump() for h in crud.get_hits(s, job_id)]
    return phenotype_report(rows)


@router.delete("/jobs/{job_id}", status_code=204)
def delete_job(job_id: int):
    with session_scope(ResultSession) as s:
        if not crud.get_job(s, job_id):
            raise HTTPException(404, "Job not found")
        crud.delete_job(s, job_id)