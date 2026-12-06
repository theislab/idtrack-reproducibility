"""The units: one row per (paper, reported string) of the association catalogue, with its lead variants' places.

Usage: python -m idtrack_reproducibility.experiments.uc_gwas.units

Reads the catalogue's associations file (the `knowledge` store's `raw/gwas-catalog-associations-full.zip`, the file
of 2026-11-19) and keeps the associations whose lead variant is one variant placed on GRCh38 (`CHR_ID` one sequence,
`CHR_POS` a number; associations of several variants or of none are counted and left out). Each association's
`REPORTED GENE(S)` is split on `,`, `;` and ` x `; `NR`, `NA` and `intergenic` (any letter case) are not genes.

A unit is a reported string of one paper (`PUBMEDID`): the paper names the gene once, at one or several of its lead
variants. Columns:

- `pmid`, `string` (as the catalogue writes it), `positions` (`<chromosome>:<position>`, `|`-joined: every lead
  variant of the paper that reports the string), `n_associations`;
- `date` (the publication's), `year`, `release_at_date` (the latest Ensembl release published on or before it; 48
  before 48), `date_added` (the first `DATE ADDED TO CATALOG` of its associations), `traits` (`DISEASE/TRAIT`,
  `|`-joined);
- `kind` (`approved`: an approved symbol of the committee today, letter case as written; `approved_case`: one with
  another letter case; `loc` (`LOC<n>`, NCBI's provisional name), `clone` (a clone-based name, `RP11-…`, `CTD-…`),
  `accession` (an accession-based name, `AC012345.1`), `orf` (`C<n>orf<m>`), `cdna` (a cDNA project's name, `FLJ…`,
  `KIAA…`, `DKFZ…`, `MGC…`), `readthrough` (two approved symbols joined by `-`), `other` (any other string));
- `changed` (1 when the string is no approved symbol today, letter case as written: the units no exact match reads);
- `fold` (`open` or `sealed`, by the paper: `names.fold(<PubMed id>)`), `part` (`through_2020`: the catalogue as it
  stood at the end of 2020, by `date_added`; `added_2021_on`: what later releases added), `held_out` (1 when the
  paper's fold is sealed or any of its units is of the later part, so that a paper, the judged unit of every table,
  lies in one half: IDTrack's answers on these units are stored and not scored until the package is frozen).

Writes `tables/units.tsv.gz`, `tables/papers.tsv.gz` (per paper: its date, release, fold, part and strings, the list
a self-dating reads) and `tables/units_counts.tsv`.
"""
import collections
import gzip
import io
import os
import re
import zipfile

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import tables as KT
from idtrack_reproducibility.experiments.uc_gwas import paths as P

COLUMNS = ("pmid", "string", "positions", "n_associations", "date", "year", "release_at_date", "date_added", "traits",
           "kind", "changed", "fold", "part", "held_out")
NOT_GENES = {"nr", "na", "intergenic", "n/a", ""}
LATER_FROM = "2021-01-01"  # the later part of the catalogue: associations first added on or after this date
SPLIT = re.compile(r"\s*(?:,|;|\sx\s)\s*")
KINDS = (
    ("loc", re.compile(r"^LOC\d+$")),
    ("clone", re.compile(r"^(RP\d+|CT[A-D]|CTC|XX[A-Za-z]*|KB|LL\d+|GS1|bP|CITF\d+)-", re.I)),
    ("accession", re.compile(r"^[A-Z]{1,2}\d{5,6}\.\d+$")),
    ("orf", re.compile(r"^C(\d+|X|Y)orf\d+", re.I)),
    ("cdna", re.compile(r"^(FLJ|KIAA|DKFZ|MGC|HSPC|PRO)\d", re.I)),
)


def kind(s, approved, approved_upper):
    if s in approved:
        return "approved"
    if s.upper() in approved_upper:
        return "approved_case"
    for k, rx in KINDS:
        if rx.search(s):
            return k
    if "-" in s:
        parts = s.split("-")
        if len(parts) >= 2 and all(p in approved for p in parts):
            return "readthrough"
    return "other"


def strings(reported):
    return [g.strip().strip('"').strip() for g in SPLIT.split(reported or "") if g.strip().strip('"').strip().lower() not in NOT_GENES]


def read_catalogue(path=None):
    """Yield (row number, {column: value}) of the catalogue's associations file."""
    path = path or P.knowledge_raw(P.CATALOGUE)
    with zipfile.ZipFile(path) as z:
        with z.open(z.namelist()[0]) as raw:
            fh = io.TextIOWrapper(raw, encoding="utf-8", errors="replace")
            head = fh.readline().rstrip("\n").split("\t")
            for i, line in enumerate(fh):
                f = line.rstrip("\n").split("\t")
                if len(f) >= len(head):
                    yield i, dict(zip(head, f))


def build(path=None):
    hg = N.Hgnc()
    dates = KT.release_dates()
    counts = collections.Counter()
    units = {}
    for _, r in read_catalogue(path):
        counts["associations"] += 1
        names = strings(r["REPORTED GENE(S)"])
        if not names:
            counts["associations_without_reported_gene"] += 1
            continue
        c, p = r["CHR_ID"].strip(), r["CHR_POS"].strip()
        if not c or not p.isdigit() or any(x in c for x in (";", " x ", ",")):
            counts["associations_not_one_placed_variant"] += 1
            continue
        counts["associations_kept"] += 1
        pmid, date, added = r["PUBMEDID"].strip(), r["DATE"].strip()[:10], r["DATE ADDED TO CATALOG"].strip()[:10]
        for s in dict.fromkeys(names):
            u = units.setdefault((pmid, s), dict(positions=set(), n=0, date=date, added=added, traits=set()))
            u["positions"].add(f"{c}:{p}")
            u["n"] += 1
            u["added"] = min(u["added"], added) if u["added"] and added else (u["added"] or added)
            u["traits"].add(r["DISEASE/TRAIT"].strip())
    os.makedirs(P.tables(), exist_ok=True)
    papers = collections.defaultdict(lambda: dict(strings=[], date="", added=""))
    out = P.tables("units.tsv.gz")
    later = {pmid for (pmid, _s), u in units.items() if u["added"] >= LATER_FROM}  # a paper lies in one half
    with gzip.open(out + ".part", "wt") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for (pmid, s), u in sorted(units.items()):
            k = kind(s, hg.approved, hg.approved_upper)
            fold = FO.fold(pmid)
            part = "added_2021_on" if u["added"] >= LATER_FROM else "through_2020"
            rel = KT.release_at(u["date"], dates) if u["date"] else P.TARGET
            row = (pmid, s, "|".join(sorted(u["positions"])), u["n"], u["date"], u["date"][:4], rel, u["added"],
                   "|".join(sorted(u["traits"])), k, int(k != "approved"), fold, part,
                   int(FO.held_out(fold) or pmid in later))
            fh.write("\t".join(map(str, row)) + "\n")
            pp = papers[pmid]
            pp["strings"].append(s)
            pp.update(date=u["date"], release=rel, fold=fold)
            pp["added"] = min(pp["added"], u["added"]) if pp["added"] else u["added"]
            counts["units"] += 1
            counts[f"units_{k}"] += 1
            counts[f"units_{fold}_{part}"] += 1
    os.replace(out + ".part", out)
    with gzip.open(P.tables("papers.tsv.gz"), "wt") as fh:
        fh.write("pmid\tdate\trelease_at_date\tfold\tpart\tstrings\n")
        for pmid, pp in sorted(papers.items()):
            part = "added_2021_on" if pp["added"] >= LATER_FROM else "through_2020"
            fh.write(f"{pmid}\t{pp['date']}\t{pp['release']}\t{pp['fold']}\t{part}\t{'|'.join(pp['strings'])}\n")
    counts["papers"] = len(papers)
    with open(P.tables("units_counts.tsv"), "w") as fh:
        for k, v in sorted(counts.items()):
            fh.write(f"{k}\t{v}\n")
    print(dict(sorted(counts.items())))


if __name__ == "__main__":
    build()
