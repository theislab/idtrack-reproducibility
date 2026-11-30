"""The papers: every article of the stored Europe PMC search pages whose title or abstract names a gene by a clone-based
or an accession-based name, with its fold.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.papers

Writes `tables/papers.tsv` (one row per paper: `unit`, `pmid`, `pmcid`, `year`, `first_published`, `cited`,
`open_access`, `fold`, `n_names`, `title`) and `tables/abstract_names.tsv` (one row per paper and name: `unit`,
`name`, `kind`).

- **Names** (`CLONE`, `ACCESSION`): Havana's clone-based names (`RP11-445H22.4`, `CTD-2510F5.4`: a clone library,
  a clone, a serial number) and GENCODE's accession-based names (`AC092718.4`: a clone's sequence accession and a
  serial number; a GenBank accession is two letters and six digits or one letter and five), after every dash is
  written `-`. A clone name without its serial number (`RP11-445H22`) names no
  gene and is not read.
- **The unit** of the fold is the paper: `PMID:<n>`, or `<source>:<id>` of Europe PMC where it has no PubMed id.
"""
import glob
import html
import json
import re
import sys

from idtrack_reproducibility.experiments.uc_lncrna import fold as F
from idtrack_reproducibility.experiments.uc_lncrna import paths as P

DASH = re.compile("[‐‑‒–—−]")
CLONE = re.compile(r"(?<![\w.-])((?:RP\d{1,2}|CT[A-D]|KB|XXbac|XXyac|LL\d{2}NC\d{2}|CH\d{2}|LA16c)-[0-9A-Z]{3,12}\.\d{1,2})"
                   r"(?![\w.])")
ACCESSION = re.compile(r"(?<![\w.-])((?:[A-Z]{2}\d{6}|[A-Z]\d{5})\.\d{1,2})(?![\w.])")


def clean(text):
    return DASH.sub("-", html.unescape(re.sub(r"<[^>]+>", " ", text or "")))


def names_in(text):
    """{name: kind} of the clone-based and accession-based names in a text."""
    t = clean(text)
    out = {n: "clone" for n in CLONE.findall(t)}
    out.update({n: "accession" for n in ACCESSION.findall(t)})
    return out


def unit_of(rec):
    return f"PMID:{rec['pmid']}" if rec.get("pmid") else f"{rec.get('source', 'EPMC')}:{rec.get('id')}"


def main(argv=None):
    papers, names = {}, []
    for p in sorted(glob.glob(P.raw("epmc", "search", "*_p*.json"))):
        for r in json.load(open(p)).get("resultList", {}).get("result", []):
            u = unit_of(r)
            if u in papers:
                continue
            found = names_in((r.get("title") or "") + " \n " + (r.get("abstractText") or ""))
            if not found:
                continue
            papers[u] = dict(unit=u, pmid=r.get("pmid") or "", pmcid=r.get("pmcid") or "", year=r.get("pubYear") or "",
                             first_published=r.get("firstPublicationDate") or "", cited=r.get("citedByCount") or 0,
                             open_access=r.get("isOpenAccess") or "N", fold=F.fold(u), n_names=len(found),
                             title=clean(r.get("title")).replace("\t", " ").strip())
            names += [dict(unit=u, name=n, kind=k) for n, k in sorted(found.items())]
    import pandas as pd
    pd.DataFrame(sorted(papers.values(), key=lambda d: d["unit"])).to_csv(P.ensure(P.tables("papers.tsv")), sep="\t",
                                                                          index=False)
    pd.DataFrame(names).to_csv(P.tables("abstract_names.tsv"), sep="\t", index=False)
    df = pd.DataFrame(papers.values())
    print(len(df), "papers;", df.groupby(["fold", "open_access"]).size().to_dict(), ";", len(names), "names")


if __name__ == "__main__":
    sys.exit(main())
