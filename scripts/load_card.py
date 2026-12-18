import csv
import logging
import subprocess

from Bio import SeqIO

from app.core.config import BLAST_DB, BLAST_FASTA, RAW_DIR
from app.db.database import RefSession, ref_engine, session_scope
from app.db.models import AMRGene, Drug, RefBase

log = logging.getLogger("load_card")
FASTA_IN = RAW_DIR / "nucleotide_fasta_protein_homolog_model.fasta"
INDEX = RAW_DIR / "aro_index.tsv"


def load_index() -> dict:
    with open(INDEX, newline="") as fh:
        return {r["ARO Accession"]: r for r in csv.DictReader(fh, delimiter="\t")}


def main():
    for f in (FASTA_IN, INDEX):
        if not f.exists():
            raise FileNotFoundError(f"Missing CARD file: {f}")

    RefBase.metadata.drop_all(ref_engine)
    RefBase.metadata.create_all(ref_engine)
    meta = load_index()
    drugs: dict[str, Drug] = {}
    n = 0

    with session_scope(RefSession) as s, open(BLAST_FASTA, "w") as out:
        for rec in SeqIO.parse(FASTA_IN, "fasta"):
            parts = rec.id.split("|")   # gb|ACC|strand|range|ARO:xxxx|name
            if len(parts) < 5 or parts[4] not in meta:
                continue
            m = meta[parts[4]]
            gene = AMRGene(
                aro_accession=parts[4],
                gene_name=m["ARO Name"],
                gene_family=m["AMR Gene Family"],
                mechanism=m["Resistance Mechanism"],
                genbank_accession=parts[1],
                length=len(rec.seq),
                sequence=str(rec.seq),
            )
            for name in {d.strip() for d in m["Drug Class"].split(";") if d.strip()}:
                gene.drugs.append(drugs.setdefault(name, Drug(name=name)))
            s.add(gene)
            s.flush()                               # assigns gene.id
            out.write(f">{gene.id}\n{rec.seq}\n")   # BLAST ID == DB primary key
            n += 1

    subprocess.run(
        ["makeblastdb", "-in", str(BLAST_FASTA), "-dbtype", "nucl", "-out", str(BLAST_DB)],
        check=True,
    )
    log.info("Loaded %d genes, %d drug classes", n, len(drugs))


if __name__ == "__main__":
    main()