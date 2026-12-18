"""Genotype-to-phenotype logic: intrinsic vs acquired genes and drug-class predictions.

The intrinsic list is specific to Escherichia coli. Edit INTRINSIC_ECOLI to adapt it.
"""
import re

import pandas as pd

# E. coli chromosomal efflux components, regulators and housekeeping genes present in
# essentially every strain. They usually give only low-level, context-dependent resistance.
INTRINSIC_ECOLI = {n.lower() for n in """
acrA acrB acrD acrE acrF acrR acrS tolC
mdtA mdtB mdtC mdtD mdtE mdtF mdtG mdtH mdtI mdtJ mdtK mdtL mdtM mdtN mdtO mdtP
emrA emrB emrD emrE emrK emrR emrY mdfA
marA marB marR soxR soxS rob robA sdiA
CRP H-NS hns evgA evgS gadW gadX cpxA cpxR baeR baeS
leuO kdpD kdpE msbA ugd PmrF YojI bacA ampC ampH
""".split()}

# Typically mobile (plasmid / transposon) resistance genes, recognised by name or family
_NAME_DIGIT = re.compile(
    r"^(ctx-m|tem|shv|oxa|kpc|ndm|vim|imp|cmy|dha|fox|mox|act|per|veb|ges|gim|spm|sim)[-(\d]", re.I)
_NAME_ANY = re.compile(
    r"^(aac|ant|aph|rmt|arm|tet|otr|sul|dfr|qnr|qep|oqx|mcr|erm|mph|msr|cat|cml|flo|fos|lnu|van|cfr|arr)", re.I)
_FAMILY = re.compile(
    r"beta-lactamase|aminoglycoside (acetyl|nucleotidyl|phospho)|ribosomal protection|"
    r"sulfonamide resistant|trimethoprim resistant|quinolone resistance protein|"
    r"phosphoethanolamine transferase|chloramphenicol acetyltransferase|rRNA methyltransferase", re.I)

NON_ANTIBIOTIC = {"disinfecting agents and antiseptics"}


def classify_gene(name, mechanism=None, family=None) -> str:
    """Return 'intrinsic', 'acquired' or 'review'."""
    n = (name or "").strip()
    key = n.lower().replace("escherichia coli ", "")
    if key in INTRINSIC_ECOLI:
        return "intrinsic"
    if _NAME_DIGIT.match(n) or _NAME_ANY.match(n) or _FAMILY.search(family or ""):
        return "acquired"
    mech = (mechanism or "").lower()
    if any(w in mech for w in ("inactivation", "replacement", "protection")):
        return "acquired"
    return "review"


def _confidence(identity: float, coverage: float) -> str:
    if identity >= 98 and coverage >= 90:
        return "high"
    if identity >= 90 and coverage >= 70:
        return "moderate"
    return "low"


def phenotype_report(hits: list[dict]) -> dict:
    """hits: list of dicts with gene_name, mechanism, gene_family, drugs, identity, coverage."""
    rows = []
    for h in hits:
        origin = classify_gene(h["gene_name"], h.get("mechanism"), h.get("gene_family"))
        for drug in [x.strip() for x in (h.get("drugs") or "").split(";") if x.strip()]:
            rows.append(dict(drug=drug, gene=h["gene_name"], origin=origin,
                             identity=h["identity"], coverage=h["coverage"]))
    origins = [classify_gene(h["gene_name"], h.get("mechanism"), h.get("gene_family")) for h in hits]
    long = pd.DataFrame(rows, columns=["drug", "gene", "origin", "identity", "coverage"])

    predictions = []
    for drug, g in long.groupby("drug"):
        acq = g[g["origin"] == "acquired"]
        rev = g[g["origin"] == "review"]
        if len(acq):
            best = acq.sort_values(["identity", "coverage"], ascending=False).iloc[0]
            call, conf, rank = "Likely resistant", _confidence(best["identity"], best["coverage"]), 0
        elif len(rev):
            call, conf, rank = "Uncertain (unclassified genes)", "low", 1
        else:
            call, conf, rank = "Intrinsic mechanisms only (low-level)", "-", 2
        predictions.append(dict(
            drug_class=drug, call=call, confidence=conf, _rank=rank,
            acquired_genes=sorted(acq["gene"].unique()),
            other_genes=sorted(set(g["gene"]) - set(acq["gene"]))))
    predictions.sort(key=lambda p: (p["_rank"], p["drug_class"]))
    for p in predictions:
        p.pop("_rank")

    resistant = [p["drug_class"] for p in predictions
                 if p["call"] == "Likely resistant" and p["drug_class"] not in NON_ANTIBIOTIC]
    n_acq, n_int, n_rev = (origins.count(k) for k in ("acquired", "intrinsic", "review"))
    mdr = len(resistant) >= 3
    if n_acq == 0:
        headline = (f"No acquired resistance genes detected. The {n_int} intrinsic gene(s) found "
                    "(efflux pumps and regulators common to E. coli) usually give only low-level resistance.")
        if n_rev:
            headline += f" {n_rev} unclassified gene(s) need manual review."
    else:
        headline = (f"{n_acq} acquired resistance gene(s) detected; likely resistant to "
                    f"{len(resistant)} antibiotic class(es).")
        if mdr:
            headline += " Predicted multidrug-resistant (3 or more classes)."
    return dict(
        summary=dict(n_acquired=n_acq, n_intrinsic=n_int, n_review=n_rev,
                     resistant_classes=resistant, mdr=mdr, headline=headline),
        predictions=predictions)