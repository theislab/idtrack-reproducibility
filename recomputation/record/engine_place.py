"""engine.record_ends.place: IDTrack's reliability answers (human, retired, decided by place, same assembly) against
the committees' gene of the target, read from the authority record's per-id table by the truth's documented rule
(the committee's own dated reading where it names a record, else Ensembl's attachment; coexisting named duplicates and
genes not listed have no truth); half by the committee's identifier (hash), sealed where the stored fold says so too.

Usage: python engine_place.py

Reads, in the data root: experiments/authority_record/tables/ensembl_ids_homo_sapiens.tsv.gz,
experiments/reliability/0.2.0/answers/homo_sapiens.tsv.gz; in this repository: src/idtrack_reproducibility/experiments/seen.tsv.
Prints the counts and the expected share per half (no file written).
"""
import hashlib
import pandas as pd

from common import DATA, REPO

D = f"{DATA}/experiments"
seen = pd.read_csv(f"{REPO}/src/idtrack_reproducibility/experiments/seen.tsv", sep="\t", dtype=str)
fold = lambda u: "sealed" if int(hashlib.sha256(f"idtrack-fold-2026-11-30:{u}".encode()).hexdigest()[:8], 16) % 2 else "open"
t = pd.read_csv(f"{D}/authority_record/tables/ensembl_ids_homo_sapiens.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
t = t[(t.retired == "1") & (t.reference_at_last == "1")]
rows = {}
for r in t.to_dict("records"):
    rd = "d" if r["d_id"] else "a"
    unit = r[f"{rd}_id"]
    if not unit:
        continue
    half = "sealed" if (fold(unit) == "sealed" or r["fold"] == "sealed") else "open"
    if r[f"{rd}_coexist"] == "1" and r[f"{rd}_coexist_named"] == "1":
        continue
    st, g, alive = r[f"{rd}_status"], r[f"{rd}_gene"].split(".")[0], r[f"{rd}_gene_alive"] == "1"
    if st == "withdrawn" or (g and not alive):
        truth = ""
    elif not g:
        continue
    else:
        truth = g
    rows[(r["gene_id"], r["last_release"])] = (truth, unit, half)
a = pd.read_csv(f"{D}/reliability/0.2.0/answers/homo_sapiens.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
a = a[(a.set == "retired") & (a.decided_by == "place") & (a.relation == "same")]
print("answers", len(a))
out = []
for r in a.itertuples(index=False):
    k = rows.get((r.gene_id, r.read))
    if k is None:
        continue
    truth, unit, half = k
    genes = [g for g in r.genes.split(";") if g]
    out.append(dict(gene_id=r.gene_id, unit=unit, half=half, truth=truth, genes=r.genes,
                    score=(1 / len(genes) if truth in genes else 0.0) if truth else (1.0 if not genes else 0.0),
                    exact=int(r.genes == truth)))
o = pd.DataFrame(out)
SEEN = set(seen.unit)
for h, x in (("sealed", o[(o.half == "sealed") & ~o.unit.isin(SEEN)]), ("both", o[~((o.half == "sealed") & o.unit.isin(SEEN))])):
    print(h, "with truth", len(x), "truth one gene", (x.truth != "").sum(), "exact", int(x.exact.sum()),
          "expected share", round(x[x.truth != ""].score.mean(), 4), "units", x.unit.nunique())
