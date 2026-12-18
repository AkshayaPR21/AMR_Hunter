import os

import httpx

API = os.getenv("AMR_API_URL", "http://127.0.0.1:8000")


class ApiError(Exception):
    pass


def _check(r: httpx.Response):
    if r.status_code >= 400:
        try:
            detail = r.json().get("detail", r.text)
        except Exception:
            detail = r.text
        raise ApiError(str(detail))
    return r.json()


def health():
    return _check(httpx.get(f"{API}/health", timeout=5))


def submit(name, identity, coverage, file_bytes=None, filename=None, sequence=None):
    data = {"name": name, "min_identity": identity, "min_coverage": coverage}
    files = None
    if file_bytes is not None:
        files = {"file": (filename, file_bytes)}
    else:
        data["sequence"] = sequence
    return _check(httpx.post(f"{API}/analyze", data=data, files=files, timeout=300))


def get_job(job_id):
    return _check(httpx.get(f"{API}/jobs/{job_id}", timeout=30))


def get_results(job_id):
    return _check(httpx.get(f"{API}/jobs/{job_id}/results", timeout=30))


def list_jobs(limit=100):
    return _check(httpx.get(f"{API}/jobs", params={"limit": limit}, timeout=30))


def delete_job(job_id):
    r = httpx.delete(f"{API}/jobs/{job_id}", timeout=30)
    if r.status_code >= 400:
        _check(r)


def search_genes(q="", drug=None, mechanism=None, limit=100):
    params = {"q": q, "limit": limit}
    if drug:
        params["drug"] = drug
    if mechanism:
        params["mechanism"] = mechanism
    return _check(httpx.get(f"{API}/genes", params=params, timeout=30))


def list_drugs():
    return _check(httpx.get(f"{API}/drugs", timeout=30))

def get_phenotype(job_id):
    return _check(httpx.get(f"{API}/jobs/{job_id}/phenotype", timeout=30))