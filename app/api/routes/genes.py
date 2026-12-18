from fastapi import APIRouter, Query

from app.api.schemas import GeneOut
from app.db import crud
from app.db.database import RefSession, session_scope

router = APIRouter(tags=["reference"])


@router.get("/genes", response_model=list[GeneOut])
def search_genes(q: str = "", drug: str | None = None, mechanism: str | None = None,
                 limit: int = Query(100, le=500)):
    with session_scope(RefSession) as s:
        return [GeneOut(id=g.id, aro_accession=g.aro_accession, gene_name=g.gene_name,
                        gene_family=g.gene_family, mechanism=g.mechanism, length=g.length,
                        drugs=sorted(d.name for d in g.drugs))
                for g in crud.search_genes(s, q, drug, mechanism, limit)]


@router.get("/drugs", response_model=list[str])
def drugs():
    with session_scope(RefSession) as s:
        return [d.name for d in crud.list_drugs(s)]