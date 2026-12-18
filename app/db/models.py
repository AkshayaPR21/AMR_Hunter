from datetime import datetime
from sqlalchemy import Column, DateTime, Float, ForeignKey, Integer, String, Table, Text
from sqlalchemy.orm import DeclarativeBase, Mapped, mapped_column, relationship


class RefBase(DeclarativeBase):
    """Reference database: AMR genes and drugs."""


class ResultBase(DeclarativeBase):
    """Results database: samples, jobs, hits."""


gene_drug = Table(
    "gene_drug", RefBase.metadata,
    Column("gene_id", ForeignKey("amr_genes.id"), primary_key=True),
    Column("drug_id", ForeignKey("drugs.id"), primary_key=True),
)


class Drug(RefBase):
    __tablename__ = "drugs"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(120), unique=True)
    genes: Mapped[list["AMRGene"]] = relationship(secondary=gene_drug, back_populates="drugs")


class AMRGene(RefBase):
    __tablename__ = "amr_genes"
    id: Mapped[int] = mapped_column(primary_key=True)
    aro_accession: Mapped[str] = mapped_column(String(20), index=True)
    gene_name: Mapped[str] = mapped_column(String(120), index=True)
    gene_family: Mapped[str | None] = mapped_column(Text)
    mechanism: Mapped[str | None] = mapped_column(Text)
    genbank_accession: Mapped[str | None] = mapped_column(String(30))
    length: Mapped[int]
    sequence: Mapped[str] = mapped_column(Text)
    drugs: Mapped[list[Drug]] = relationship(secondary=gene_drug, back_populates="genes")


class Sample(ResultBase):
    __tablename__ = "samples"
    id: Mapped[int] = mapped_column(primary_key=True)
    name: Mapped[str] = mapped_column(String(200))
    total_length: Mapped[int] = mapped_column(default=0)
    n_contigs: Mapped[int] = mapped_column(default=0)
    uploaded_at: Mapped[datetime] = mapped_column(DateTime, default=datetime.utcnow)
    jobs: Mapped[list["Job"]] = relationship(back_populates="sample", cascade="all, delete-orphan")


class Job(ResultBase):
    __tablename__ = "jobs"
    id: Mapped[int] = mapped_column(primary_key=True)
    sample_id: Mapped[int] = mapped_column(ForeignKey("samples.id"))
    status: Mapped[str] = mapped_column(String(20), default="pending")  # pending/running/done/failed
    min_identity: Mapped[float] = mapped_column(Float, default=90.0)
    min_coverage: Mapped[float] = mapped_column(Float, default=60.0)
    started_at: Mapped[datetime] = mapped_column(DateTime, default=datetime.utcnow)
    finished_at: Mapped[datetime | None] = mapped_column(DateTime)
    error: Mapped[str | None] = mapped_column(Text)
    sample: Mapped[Sample] = relationship(back_populates="jobs")
    hits: Mapped[list["Hit"]] = relationship(back_populates="job", cascade="all, delete-orphan")


class Hit(ResultBase):
    __tablename__ = "hits"
    id: Mapped[int] = mapped_column(primary_key=True)
    job_id: Mapped[int] = mapped_column(ForeignKey("jobs.id"), index=True)
    # No cross-database foreign key, so gene info is copied in
    gene_id: Mapped[int]
    gene_name: Mapped[str] = mapped_column(String(120))
    gene_family: Mapped[str | None] = mapped_column(Text)
    mechanism: Mapped[str | None] = mapped_column(Text)
    drugs: Mapped[str | None] = mapped_column(Text)      # "; "-joined
    contig: Mapped[str] = mapped_column(String(200))
    query_start: Mapped[int]
    query_end: Mapped[int]
    gene_start: Mapped[int]    # region of the reference gene that aligned
    gene_end: Mapped[int]
    gene_length: Mapped[int]
    strand: Mapped[str] = mapped_column(String(1))
    identity: Mapped[float]
    coverage: Mapped[float]
    evalue: Mapped[float]
    bitscore: Mapped[float]
    job: Mapped[Job] = relationship(back_populates="hits")
