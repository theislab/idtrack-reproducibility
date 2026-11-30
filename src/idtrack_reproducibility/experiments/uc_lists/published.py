"""A names-only published table with no stated release: the LINCS L1000 gene table (GSE92742's `gene_info`), read by
its symbols, judged by its authors' second identifier.

    python -m idtrack_reproducibility.experiments.uc_lists.published --data <data root> --vocabularies-raw <raw> \
        --authority-tables <experiments>/authority_record/tables

The table's 12,328 rows pair an NCBI Gene number (`pr_gene_id`) with a symbol (`pr_gene_symbol`); the release of the
names is stated nowhere (its makers took the symbols from NCBI Gene when it was made). Its symbols are the list; the
truth of a row is the gene NCBI's own record links today to the authors' number (`ncbi_fate_<organism>.tsv.gz` of the
authority experiment: the number followed through NCBI's replacements, then NCBI's Ensembl link), a truth outside
Ensembl's naming. The file is read from the vocabularies experiment's store (fetched there, never again); its fold is
that of its checksum. Writes the list as the frame writes one (`derived/frame/rows/<content>.tsv.gz`, the truth id
beside each symbol) and `derived/published/lists.tsv`.
"""
import argparse
import csv
import gzip
import os

from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.experiments.uc_lists import frame as F

TABLES = {"lincs_l1000_gene_info": dict(file="lincs_l1000/GSE92742_Broad_LINCS_gene_info.txt.gz",
                                        address="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE92nnn/GSE92742/suppl/"
                                                "GSE92742_Broad_LINCS_gene_info.txt.gz",
                                        number="pr_gene_id", symbol="pr_gene_symbol", organism="homo_sapiens")}


def ncbi_links(tables, organism):
    out = {}
    with gzip.open(os.path.join(tables, f"ncbi_fate_{organism}.tsv.gz"), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            e = r["ensembl_ncbi_today"]
            out[r["ncbi_gene_id"]] = (r["fate"], e if e and " " not in e and "|" not in e else "")
    return out


def build(data, vraw, tables):
    out = []
    for name, t in TABLES.items():
        path = os.path.join(vraw, t["file"])
        sha = D.checksum(path)
        links = ncbi_links(tables, t["organism"])
        with gzip.open(path, "rt") as fh:
            rows = list(csv.DictReader(fh, delimiter="\t"))
        pairs, fates = [], {}
        for r in rows:
            fate, e = links.get(r[t["number"]], ("absent", ""))
            pairs.append((e, r[t["symbol"]]))
            fates[fate] = fates.get(fate, 0) + 1
        ck = F.content_key(pairs)
        D.write_tsv(D.derived(data, "frame", "rows", f"{ck}.tsv.gz"),
                    ({"row": i, "gene_id": a, "symbol": b} for i, (a, b) in enumerate(pairs)), ["row", "gene_id", "symbol"])
        out.append(dict(name=name, organism=t["organism"], address=t["address"], file_sha256=sha, content=ck,
                        fold=D.fold_of(sha), rows=len(pairs), with_truth=sum(1 for a, _ in pairs if a),
                        ncbi_fates=" ".join(f"{k}:{v}" for k, v in sorted(fates.items()))))
        print(name, len(pairs), D.fold_of(sha), fates, flush=True)
    D.write_tsv(D.derived(data, "published", "lists.tsv"), out)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--vocabularies-raw", required=True)
    ap.add_argument("--authority-tables", required=True)
    a = ap.parse_args(argv)
    build(a.data, a.vocabularies_raw, a.authority_tables)


if __name__ == "__main__":
    main()
