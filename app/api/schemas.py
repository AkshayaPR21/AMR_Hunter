from datetime import datetime

from pydantic import BaseModel, ConfigDict


class HitOut(BaseModel):
    model_config = ConfigDict(from_attributes=True)
    id: int
    gene_id: int
    gene_name: str
    gene_family: str | None
    mechanism: str | None
    drugs: str | None
    contig: str
    query_start: int
    query_end: int
    gene_start: int
    gene_end: int
    gene_length: int
    strand: str
    identity: float
    coverage: float
    evalue: float
    bitscore: float
    origin: str = "review"


class JobOut(BaseModel):
    id: int
    sample_id: int
    sample_name: str
    status: str
    min_identity: float
    min_coverage: float
    started_at: datetime
    finished_at: datetime | None
    error: str | None
    n_hits: int
    total_length: int = 0
    n_contigs: int = 0


class ResultOut(BaseModel):
    job: JobOut
    hits: list[HitOut]


class GeneOut(BaseModel):
    id: int
    aro_accession: str
    gene_name: str
    gene_family: str | None
    mechanism: str | None
    length: int
    drugs: list[str]


class PredictionOut(BaseModel):
    drug_class: str
    call: str
    confidence: str
    acquired_genes: list[str]
    other_genes: list[str]


class PhenotypeSummary(BaseModel):
    n_acquired: int
    n_intrinsic: int
    n_review: int
    resistant_classes: list[str]
    mdr: bool
    headline: str


class PhenotypeOut(BaseModel):
    summary: PhenotypeSummary
    predictions: list[PredictionOut]