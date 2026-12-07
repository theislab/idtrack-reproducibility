"""Fetch every outside file the experiment reads, once, into the store (`store.py`).

Usage:
  python -m idtrack_reproducibility.experiments.uc_lncrna.fetch imports --from <origin>=<folder> ...
  python -m idtrack_reproducibility.experiments.uc_lncrna.fetch fulltext [--half open|sealed|both] [--limit n]
  python -m idtrack_reproducibility.experiments.uc_lncrna.fetch cohorts

- `imports`: the files that earlier studies of this programme fetched and that this experiment reads, moved into the
  store with their first fetch's record (`IMPORTS`: the origin's record file, the stored name, the address): Europe
  PMC's search pages of the clone-name and accession-name queries, the target release's transcript sequences, the Xena
  GDC hub's gene map of GENCODE 36. Each origin is a folder with a record file (`SOURCES.tsv`) of address, time, bytes
  and sha256; the sha256 is checked on the bytes. An origin is given by `--from <origin>=<folder>` or by its variable
  (`ORIGIN_ENV`). Without either, the files of an archived release (Ensembl's sequences, the hub's gene map: `REFETCH`)
  are fetched from their addresses, and the search pages, a search's answer of its day, must already be in the store
  (from the mirror of the stores).
- `fulltext`: the full text of every paper of `tables/papers.tsv` that Europe PMC lists in open access, the open half
  first. Asked of NCBI's E-utilities (`efetch`,
  database `pmc`, forty PMCIDs a request, `BATCH`), whose PubMed Central serves the same JATS files as Europe PMC
  (Europe PMC's own full-text service answers one article a request, in ten to fifty seconds each when this was
  written); a paper that the batch does not return whole (no body) is asked of Europe PMC
  (`/<PMCID>/fullTextXML`) with `--europepmc`.
- `cohorts`: for each TCGA project that a chosen signature of either half names (`tables/signature_choice.tsv`,
  `tables/signature_choice_sealed.tsv`), the GDC hub's STAR FPKM matrix and its survival table.

A failed request is read by its class (`store.py`): a file fetched from its address by `imports` and a cohort's files
are needed, and one that cannot be had ends the step with a non-zero exit, each named with its status, after the
step's other requests were asked; a batch or a paper of `fulltext` is passed over only on the service's answer that it
holds no such record (HTTP 404 or 410), and any other failure ends the step the same way, so that no paper is read as
one without a full text because of a passing failure.
"""
import argparse
import csv
import os
import sys

from idtrack_reproducibility.experiments.uc_lncrna import paths as P
from idtrack_reproducibility.experiments.survey import store as SV
from idtrack_reproducibility.experiments.uc_lncrna import store as ST

XENA = "https://gdc.xenahubs.net/download/"
EPMC_SEARCH = ST.EPMC + "search"

# (origin, its record's address column, stored path in the origin, stored name here)
IMPORTS = [
    ("noncoding", f"epmc/{q}_p{i:03d}.json", f"epmc/search/{q}_p{i:03d}.json")
    for q, n in (("rp", 5), ("acc", 5)) for i in range(n)
] + [
    ("sequence", f"release-{P.SNAPSHOT}/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz", P.FASTAS[0]),
    ("sequence", f"release-{P.SNAPSHOT}/fasta/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz", P.FASTAS[1]),
    ("cancer", "xena_gdc_gencode.v36.annotation.gtf.gene.probemap", "xena/gencode.v36.annotation.gtf.gene.probemap"),
]


def _records(origin, folder):
    """{stored path in the origin: (address, time, bytes, sha256)} from the origin's `SOURCES.tsv`."""
    out = {}
    with open(os.path.join(folder, "SOURCES.tsv")) as fh:
        rows = list(csv.reader(fh, delimiter="\t"))
    head = rows[0]
    if head[:2] == ["address", "path"]:  # the sequence study's record: address, path, time, bytes, sha256
        for r in rows[1:]:
            out[r[1]] = (r[0], r[2], r[3], r[4])
    else:  # address, time, bytes, sha256[, path]
        for r in rows:
            if len(r) < 4 or r[0] in ("address", "NOTE"):
                continue
            path = r[4] if len(r) > 4 and r[4] else os.path.basename(r[0].split("?")[0])
            out[path] = (r[0], r[1], r[2], r[3])
    return out


ORIGIN_ENV = {"noncoding": "IDTRACK_UC_LNCRNA_FROM_NONCODING", "sequence": "IDTRACK_UC_LNCRNA_FROM_SEQUENCE",
              "cancer": "IDTRACK_UC_LNCRNA_FROM_CANCER"}


# The imported files an address serves again byte for byte: {stored name here: address}.
REFETCH = {
    P.FASTAS[0]: f"https://ftp.ensembl.org/pub/release-{P.SNAPSHOT}/fasta/homo_sapiens/cdna/"
                 "Homo_sapiens.GRCh38.cdna.all.fa.gz",
    P.FASTAS[1]: f"https://ftp.ensembl.org/pub/release-{P.SNAPSHOT}/fasta/homo_sapiens/ncrna/"
                 "Homo_sapiens.GRCh38.ncrna.fa.gz",
    "xena/gencode.v36.annotation.gtf.gene.probemap": f"{XENA}gencode.v36.annotation.gtf.gene.probemap",
}


def imports(origins):
    for o, env in ORIGIN_ENV.items():
        if o not in origins and os.environ.get(env):
            origins[o] = os.environ[env]
    s = ST.Store()
    fetcher = ST.Fetcher(store=s)
    recs = {o: _records(o, f) for o, f in origins.items()}
    for origin, src, name in IMPORTS:
        if origin not in origins:
            if name in REFETCH and not s.has(name):
                row = fetcher.need(fetcher.download(REFETCH[name], name))
                print(name, "fetched from its address", row.get("http_status"), row.get("bytes"), flush=True)
                continue
            print("skipped (origin not given)" + (" (already stored)" if s.has(name) else ""), origin, src)
            continue
        if src not in recs[origin]:
            # the cancer study's record names its files by address; its local names are prefixed
            alt = [k for k, v in recs[origin].items() if v[0].rstrip("/").endswith(src.replace("xena_gdc_", ""))]
            if not alt:
                raise SystemExit(f"{origin}: no record of {src}")
            rec = recs[origin][alt[0]]
        else:
            rec = recs[origin][src]
        url, when, size, sha = rec
        row = s.import_file(os.path.join(origins[origin], src), name, url, when, sha, f"{origin}:{src}")
        print(name, row["bytes"], row["sha256"][:12])
    fetcher.end()


BATCH = 40
EFETCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"


def wanted(half):
    rows = list(csv.DictReader(open(P.tables("papers.tsv")), delimiter="\t"))
    want = [r for r in rows if r["pmcid"] and r["open_access"] == "Y" and (half == "both" or r["fold"] == half)]
    want.sort(key=lambda r: (r["fold"] != "open", r["pmcid"]))
    return want


def fulltext(half="open", limit=None, europepmc=False):
    """The full texts of the papers Europe PMC lists in open access: NCBI's batches, else Europe PMC one by one."""
    from idtrack_reproducibility.experiments.uc_lncrna import fulltext as FT
    if not europepmc:
        f = ST.Fetcher()
        have = set(FT.stored_articles())
        want = [r for r in wanted(half) if r["pmcid"] not in have][: limit or None]
        for i in range(0, len(want), BATCH):
            ids = [r["pmcid"] for r in want[i:i + BATCH]]
            name = f"ncbi/pmc/{ids[0]}_{len(ids)}.xml"
            row = f.get(EFETCH, name, ",".join(ids), params=dict(db="pmc", id=",".join(x[3:] for x in ids),
                                                                retmode="xml", tool=SV.TOOL), ext="xml")
            print(name, row.get("http_status"), row.get("bytes"), row.get("error"), flush=True)
            f.candidate(row)
        f.end()
        return
    f = ST.Fetcher()
    have = set(FT.stored_articles(whole=True))
    want = [r for r in wanted(half) if r["pmcid"] not in have]
    n = 0
    for r in want[: limit or None]:
        name = f"epmc/fulltext/{r['pmcid']}.xml"
        if f.store.has(name):
            continue
        row = f.get(f"{ST.EPMC}{r['pmcid']}/fullTextXML", name, r["unit"], ext="xml")
        f.candidate(row)
        n += 1
        if n % 50 == 0:
            print(n, "asked", r["pmcid"], row.get("http_status"), flush=True)
    print("asked", n, "of", len(want))
    f.end()


def cohorts():
    f = ST.Fetcher()
    choices = [p for p in (P.tables("signature_choice.tsv"), P.tables("signature_choice_sealed.tsv"))
               if os.path.exists(p)]
    projects = sorted({r["project"] for c in choices for r in csv.DictReader(open(c), delimiter="\t") if r["project"]})
    for p in projects:
        for kind in ("star_fpkm.tsv.gz", "survival.tsv.gz"):
            name = f"xena/TCGA-{p}.{kind}"
            row = f.need(f.download(f"{XENA}TCGA-{p}.{kind}", name, p))
            print(name, row.get("http_status"), row.get("bytes"), row.get("error"), flush=True)
    f.end()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="what", required=True)
    a = sub.add_parser("imports")
    a.add_argument("--from", dest="origins", action="append", default=[], help="<origin>=<folder>")
    b = sub.add_parser("fulltext")
    b.add_argument("--half", default="open", choices=("open", "sealed", "both"))
    b.add_argument("--limit", type=int)
    b.add_argument("--europepmc", action="store_true", help="ask Europe PMC for the papers no batch returned whole")
    sub.add_parser("cohorts")
    args = ap.parse_args(argv)
    if args.what == "imports":
        imports(dict(o.split("=", 1) for o in args.origins))
    elif args.what == "fulltext":
        fulltext(args.half, args.limit, args.europepmc)
    else:
        cohorts()


if __name__ == "__main__":
    sys.exit(main())
