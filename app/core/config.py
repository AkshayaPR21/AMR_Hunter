import logging
import os
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parents[2]
DATA_DIR = BASE_DIR / "data"
RAW_DIR = DATA_DIR / "raw"
UPLOAD_DIR = DATA_DIR / "uploads"
BLAST_DIR = DATA_DIR / "blastdb"
BLAST_FASTA = BLAST_DIR / "amr_genes.fasta"
BLAST_DB = BLAST_DIR / "amr_genes"

# Two separate databases; swap to PostgreSQL by changing these URLs
REF_DB_URL = os.getenv("AMR_REF_DB", f"sqlite:///{DATA_DIR / 'reference.db'}")
RESULT_DB_URL = os.getenv("AMR_RESULT_DB", f"sqlite:///{DATA_DIR / 'results.db'}")

MAX_UPLOAD_MB = int(os.getenv("AMR_MAX_UPLOAD_MB", "1024"))

for d in (UPLOAD_DIR, BLAST_DIR, BASE_DIR / "logs"):
    d.mkdir(parents=True, exist_ok=True)

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    handlers=[logging.FileHandler(BASE_DIR / "logs" / "app.log"), logging.StreamHandler()],
)