"""The public data of each experiment: its accessions, by kind (docs/paper.md, "The accessions").

`paper accessions --to <manuscript>` writes

- `supplementary/accessions.tsv.gz`: one row per experiment, kind and accession, with the first file and column of
  the benchmark repository that lists it, the date it was first fetched, the address it was fetched from and the
  status of that fetch;
- `generated/accessions.tex`: the rows of the supplement's table of public data, one per experiment and kind:
  `experiment & kind & count & listed in`.

An experiment's accessions are read from two places, in this order: its own table of items, where its items are
not files (`ITEMS`: a GEO series, a paper, a vendor's dataset), and its manifest of fetched files
(`src/idtrack_reproducibility/experiments/<name>/fetched.tsv` or `.tsv.gz`), from each row's address and stored
path. A kind is told by a pattern alone (`KINDS`); a value of an item table that no pattern tells is a vendor's
dataset when the experiment's manifest fetched a vendor's dataset of that name, and otherwise it is left out and
counted (`Accessions.untold`). Rules:

- an accession counts once per experiment and kind; the count of the table is of distinct accessions;
- a fetch answered with a status other than 200, or 206 for a range of bytes asked, is listed with its status and
  not counted, unless another fetch of the same accession succeeded;
- an accession named in an item table is counted whether or not the manifest fetched it: the item table is the
  experiment's own list of what it read, through its own fetches or a service's files read in place;
- `listed in` is the first file and column that names the accession: the item table before the manifest, the
  manifest's address before its stored path;
- data an experiment reads only through another experiment (its stored files or its list of items) are in that
  other experiment's manifest and item table and are not counted again.

An item table is read from the benchmark repository (`results/experiments/<name>/...`) where it is published there,
and otherwise from the data root (`experiments/<name>/...`), which is then named in `listed in`. An experiment whose
item table is in neither place is named in `Accessions.missing` and its rows are read from its manifest alone.
"""
from __future__ import annotations

import csv
import gzip
import io
import re
from collections.abc import Callable, Iterator
from dataclasses import dataclass, field
from pathlib import Path

from idtrack_reproducibility.paper.tables import latex_text

__all__ = ["FILE", "ITEMS", "KINDS", "ROWS", "Accessions", "Item", "check", "collect", "write", "written"]

FILE = "supplementary/accessions.tsv.gz"
"""The full list, in the manuscript: gzipped, with no time stamp and no file name in its header, so that the same
list gives the same bytes."""
ROWS = "generated/accessions.tex"
"""The rows of the supplement's table, in the manuscript."""
MANIFESTS = "src/idtrack_reproducibility/experiments"
COLUMNS = ("experiment", "kind", "accession", "listed_in", "fetched", "status", "url")
COLUMN_WORDS = (
    ("experiment", "the experiment, by its folder in the benchmark repository (src/idtrack_reproducibility/experiments/)"),
    ("kind", "the kind of accession: GEO series, samples or platforms, ArrayExpress studies, PRIDE datasets, PubMed "
             "records, PubMed Central articles, Zenodo records, figshare items, a vendor's datasets, UniProt entries, "
             "CELLxGENE collections and datasets, TCGA projects, cBioPortal studies, models, code repositories, "
             "Dataverse and GDC files, or database releases (a database and its release, version or date)"),
    ("accession", "the accession"),
    ("listed_in", "the first file of the benchmark repository, and its column, that names the accession: the "
                  "experiment's own table of items, or its manifest of fetched files (fetched.tsv, by the address or "
                  "the stored path of a fetch); 'data root:' marks a table of items read from the data root"),
    ("fetched", "the date of the fetch of the address in url (empty: named by the table of items, not fetched as a "
                "file of its own)"),
    ("status", "the status of that fetch: 200, or 206 for a range of bytes asked; any other status is listed and "
               "not counted"),
    ("url", "the address fetched"))
"""The columns of the full list, in a reader's words (the supplementary files' README)."""
OK = ("200", "206")
"""The statuses of a fetch that succeeded: the whole file, or the range of bytes asked."""


@dataclass(frozen=True)
class Item:
    """An experiment's own table of items: a file under its results, the columns that hold accessions and, where
    only some rows are items, the rows to keep (column to value)."""

    experiment: str
    file: str
    columns: tuple[str, ...]
    keep: tuple[tuple[str, str], ...] = ()


ITEMS = (Item("survey", "records/census/figure1_series.tsv", ("series",)),
         Item("uc_lists", "derived/reference/deposits.tsv", ("series",)),
         Item("uc_models", "derived/deposits/index.tsv", ("unit",)),
         Item("uc_gwas", "tables/papers.tsv.gz", ("pmid",)),
         Item("uc_lncrna", "tables/papers.tsv", ("pmid", "pmcid")),
         Item("practice", "records/coded_r1.tsv", ("pmcid",)),
         Item("recount", "tables/0.2.0/costs.tsv", ("library",)),
         Item("portal", "derived/intake_datasets.tsv", ("series",)),
         Item("integration", "derived/accept/trials.tsv", ("series",), (("verdict", "accepted"),)))
"""Each experiment's own table of items, where its items are not files. The vocabularies' roster lies with the
experiment's code (`ROSTER`)."""
ROSTER = Item("vocabularies", f"{MANIFESTS}/vocabularies/roster.tsv", ("address",))

_B = r"(?<![A-Za-z0-9])"


def _one(prefix: str) -> Callable[[re.Match], str]:
    return lambda m: prefix + m.group(1)


KINDS: tuple[tuple[str, re.Pattern, Callable[[re.Match], str]], ...] = (
    ("GEO series", re.compile(_B + r"(GSE\d+)(?![0-9n])"), lambda m: m.group(1)),
    ("GEO samples", re.compile(_B + r"(GSM\d+)(?![0-9n])"), lambda m: m.group(1)),
    ("GEO platforms", re.compile(_B + r"(GPL\d+)(?![0-9n])"), lambda m: m.group(1)),
    ("ArrayExpress studies", re.compile(_B + r"(E-[A-Z]{4}-\d+)(?!\d)"), lambda m: m.group(1)),
    ("PRIDE datasets", re.compile(_B + r"(PXD\d+)(?!\d)"), lambda m: m.group(1)),
    ("PubMed Central articles", re.compile(_B + r"(PMC\d+)(?!\d)"), lambda m: m.group(1)),
    ("PubMed records", re.compile(r"(?:/MED/|pubmed/)(\d+)(?!\d)"), lambda m: m.group(1)),
    ("Zenodo records", re.compile(r"zenodo\.org/(?:api/)?records?/(\d+)"), _one("zenodo:")),
    ("figshare items", re.compile(r"figshare\.com/(?:v2/articles/|articles/(?:[^/]+/)*|ndownloader/articles/)(\d+)"),
     _one("figshare:")),
    ("figshare items", re.compile(r"ndownloader\.figshare\.com/files/(\d+)"), _one("figshare file:")),
    ("Dataverse files", re.compile(r"dataverse\.[a-z.]+/api/access/datafile/(\d+)"), lambda m: m.group(1)),
    ("GDC files", re.compile(r"api\.gdc\.cancer\.gov/data/([0-9a-f-]{36})"), lambda m: m.group(1)),
    ("vendor datasets", re.compile(r"10xgenomics\.com/samples/[^/]+/[^/]+/([^/?]+)/"), lambda m: m.group(1)),
    ("UniProt entries", re.compile(r"rest\.uniprot\.org/unisave/([A-Z0-9]+)"), lambda m: m.group(1)),
    ("CELLxGENE collections", re.compile(r"cellxgene\.cziscience\.com/curation/v1/collections/([0-9a-f-]{36})"),
     lambda m: m.group(1)),
    ("CELLxGENE datasets", re.compile(r"datasets\.cellxgene\.cziscience\.com/([0-9a-f-]{36})"),
     lambda m: m.group(1)),
    ("TCGA projects", re.compile(r"xenahubs\.net/download/(TCGA-[A-Z]+)"), lambda m: m.group(1)),
    ("TCGA projects", re.compile(r"gdac\.broadinstitute\.org/runs/[^/]+/data/([A-Z]+)/"), _one("TCGA-")),
    ("cBioPortal studies", re.compile(r"cBioPortal/datahub/[^/]+/public/([^/]+)/"), lambda m: m.group(1)),
    ("models", re.compile(r"huggingface\.co/([^/]+/[^/]+)/"), _one("Hugging Face ")),
    ("models", re.compile(r"celltypist\.cog\.sanger\.ac\.uk/models/([^/]+)/(v\d+)/"),
     lambda m: f"CellTypist {m.group(1)} {m.group(2)}"),
    ("code repositories", re.compile(r"(?:raw\.githubusercontent\.com|media\.githubusercontent\.com/media|"
                                     r"//github\.com)/([^/ ]+/[^/ ]+)/"), lambda m: m.group(1)),
    ("database releases", re.compile(r"ensembl\.org/.*?release-(\d+)"), _one("Ensembl ")),
    ("database releases", re.compile(r"//([a-z]{3}\d{4})\.archive\.ensembl\.org/"), _one("Ensembl archive site ")),
    ("database releases", re.compile(r"Gencode_(human|mouse)/release_(M?\d+)"),
     lambda m: f"GENCODE {m.group(1)} {m.group(2)}"),
    ("database releases", re.compile(r"(?<![A-Za-z])gencode\.v(M?)(\d+)\."),
     lambda m: f"GENCODE {'mouse M' if m.group(1) else 'human '}{m.group(2)}"),
    ("database releases", re.compile(r"(hgnc|vgnc)_complete_set_(\d{4}-\d{2}-\d{2})"),
     lambda m: f"{m.group(1).upper()} complete set {m.group(2)}"),
    ("database releases", re.compile(r"withdrawn_(\d{4}-\d{2}-\d{2})"), _one("HGNC withdrawn list ")),
    ("database releases", re.compile(r"bioconductor\.org/packages/[^/]+/data/annotation/src/contrib/"
                                     r"([A-Za-z0-9.]+)_([\d.]+)\.tar\.gz"),
     lambda m: f"Bioconductor {m.group(1)} {m.group(2)}"),
    ("database releases", re.compile(r"ftp\.ncbi\.nlm\.nih\.gov/gene/DATA/([^/?]+)"), _one("NCBI Gene ")),
    ("database releases", re.compile(r"ftp\.ncbi\.nlm\.nih\.gov/pub/clinvar/(?:[^/]+/)*([^/?]+)"), _one("ClinVar ")),
    ("database releases", re.compile(r"gwas/releases/([^/]+)/"), _one("GWAS Catalog ")),
    ("database releases", re.compile(r"stringdb[^/]*/download/[^/]*?\.v([\d.]+)/"), _one("STRING v")),
    ("database releases", re.compile(r"adult-gtex/.*?/(v\d+)/"), _one("GTEx ")),
    ("database releases", re.compile(r"cell-census/(\d{4}-\d{2}-\d{2})/"), _one("CELLxGENE Census ")),
    ("database releases", re.compile(r"msigdb/release/([^/]+)/"), _one("MSigDB ")),
    ("database releases", re.compile(r"gnomad/release/([\d.]+)/"), _one("gnomAD ")),
    ("database releases", re.compile(r"libraryName=([A-Za-z0-9_]+)"), _one("Enrichr library ")),
)
"""Each kind of accession, the pattern that tells it in an address, a stored path or a cell, and the accession the
match names. A value may name several (a sample's file under its series names both)."""
_PMID_COLUMN = "pmid"
_DIGITS = re.compile(r"\d+")


@dataclass
class Accessions:
    """What `collect` read: the rows of the full list, the items no pattern tells and the item tables found in
    neither place."""

    rows: list[dict[str, str]] = field(default_factory=list)
    untold: dict[str, int] = field(default_factory=dict)
    unclassified: dict[str, int] = field(default_factory=dict)
    missing: list[str] = field(default_factory=list)


def _open(path: Path) -> io.TextIOBase:
    return gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else open(
        path, encoding="utf-8", newline="")


def _rows(path: Path) -> Iterator[dict[str, str]]:
    csv.field_size_limit(1 << 30)
    with _open(path) as fh:
        yield from csv.DictReader(fh, delimiter="\t")


def _names(text: str) -> Iterator[tuple[str, str]]:
    for kind, pattern, name in KINDS:
        for m in pattern.finditer(text):
            yield kind, name(m)


def _manifest(repository: Path, experiment: str) -> Path | None:
    for name in ("fetched.tsv", "fetched.tsv.gz"):
        path = repository / MANIFESTS / experiment / name
        if path.exists():
            return path
    return None


def _item_path(repository: Path, data: Path | None, item: Item) -> tuple[Path, str] | None:
    if item is ROSTER:
        path = repository / item.file
        return (path, item.file) if path.exists() else None
    rel = f"results/experiments/{item.experiment}/{item.file}"
    if (repository / rel).exists():
        return repository / rel, rel
    if data is not None and (data / "experiments" / item.experiment / item.file).exists():
        return data / "experiments" / item.experiment / item.file, f"data root: experiments/{item.experiment}/{item.file}"
    return None


def collect(repository: Path, data: Path | None = None) -> Accessions:
    """Every experiment's accessions, from its item table and its manifest, by the module's rules."""
    repository = Path(repository)
    out = Accessions()
    found: dict[tuple[str, str, str], dict[str, str]] = {}
    experiments = sorted(p.parent.name for p in (repository / MANIFESTS).glob("*/fetched.tsv*"))
    vendor: dict[str, set[str]] = {e: set() for e in experiments}
    fetched: dict[str, list[tuple[str, str, dict[str, str]]]] = {}
    for e in experiments:
        path = _manifest(repository, e)
        rel = path.relative_to(repository).as_posix()
        hits: list[tuple[str, str, dict[str, str]]] = []
        none = 0
        for r in _rows(path):
            if not (r.get("url") or "").strip():
                continue
            named = [(k, a, f"{rel}:url") for k, a in _names(r["url"])]
            seen = {(k, a) for k, a, _ in named}
            named += [(k, a, f"{rel}:path") for k, a in _names(r.get("path", "")) if (k, a) not in seen]
            if not named:
                none += 1
            for k, a, where in named:
                hits.append((k, a, {"listed_in": where, "fetched": r.get("fetched", ""), "status": r.get("status", ""),
                                    "url": r["url"]}))
                if k == "vendor datasets":
                    vendor[e].add(a)
        fetched[e] = hits
        if none:
            out.unclassified[e] = none
    for item in (*ITEMS, ROSTER):
        e = item.experiment
        where = _item_path(repository, data, item)
        if where is None:
            out.missing.append(f"{e}: {item.file}")
            continue
        path, rel = where
        untold = 0
        for r in _rows(path):
            if any(r.get(c) != v for c, v in item.keep):
                continue
            for c in item.columns:
                value = (r.get(c) or "").strip()
                if not value:
                    continue
                names = list(_names(value))
                if not names and c == _PMID_COLUMN and _DIGITS.fullmatch(value):
                    names = [("PubMed records", value)]
                if not names and value in vendor.get(e, ()):
                    names = [("vendor datasets", value)]
                if not names:
                    untold += 1
                for k, a in names:
                    found.setdefault((e, k, a), {"listed_in": f"{rel}:{c}", "fetched": "", "status": "",
                                                 "url": ""})
        if untold:
            out.untold[e] = untold
    fetch: dict[tuple[str, str, str], dict[str, str]] = {}
    for e, hits in fetched.items():
        for k, a, row in hits:
            have = fetch.get((e, k, a))
            if have is None or (have["status"] not in OK and row["status"] in OK):
                fetch[(e, k, a)] = row
    for key, row in fetch.items():
        listed = found[key]["listed_in"] if key in found else row["listed_in"]
        found[key] = {**row, "listed_in": listed}
    out.rows = [{"experiment": e, "kind": k, "accession": a, **v} for (e, k, a), v in sorted(found.items())]
    return out


def counted(row: dict[str, str]) -> bool:
    """A row counts when its fetch succeeded or when an item table names it without a fetch."""
    return row["status"] in OK or (row["status"] == "" and not row["url"])


def _path_tex(text: str) -> str:
    return "\\texttt{" + latex_text(text).replace("/", "/\\allowbreak ") + "}"


def _listed(where: list[str]) -> str:
    """The files and columns of one row of the printed table: a manifest by its file name alone (the text names its
    folder), an item table by its path; the columns of one file together."""
    files: dict[str, list[str]] = {}
    for w in where:
        path, _, column = w.rpartition(":")
        if path.startswith(MANIFESTS + "/"):
            path = path.rsplit("/", 1)[1]
        files.setdefault(path, []).append(column)
    return "; ".join(_path_tex(f"{path}:{','.join(sorted(columns))}") for path, columns in sorted(files.items()))


def table_text(rows: list[dict[str, str]]) -> str:
    """The rows of the supplement's table: experiment, kind, the count of distinct accessions counted, and the
    files and columns that list them."""
    groups: dict[tuple[str, str], tuple[set[str], list[str]]] = {}
    for r in rows:
        if not counted(r):
            continue
        names, where = groups.setdefault((r["experiment"], r["kind"]), (set(), []))
        names.add(r["accession"])
        if r["listed_in"] not in where:
            where.append(r["listed_in"])
    lines = ["% Generated by `idtrack-repro paper accessions --to` (idtrack-reproducibility): experiment, kind, "
             "accessions, listed in. Never edited by hand."]
    for (e, k), (names, where) in sorted(groups.items()):
        lines.append(f"{latex_text(e)} & {latex_text(k)} & {len(names):,} & "
                     + _listed(where) + " \\\\")
    return "\n".join(lines) + "\n"


def list_text(rows: list[dict[str, str]]) -> str:
    """The full list: tab-separated, one header row."""
    out = io.StringIO()
    w = csv.DictWriter(out, fieldnames=COLUMNS, delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return out.getvalue()


def gzipped(text: str) -> bytes:
    """The text gzipped the same way every time: modification time 0 and no file name in the header."""
    return gzip.compress(text.encode("utf-8"), compresslevel=9, mtime=0)


def written(repository: Path, data: Path | None = None) -> tuple[dict[str, bytes], Accessions]:
    """({path in the manuscript: its bytes}, what was read)."""
    acc = collect(repository, data)
    return {FILE: gzipped(list_text(acc.rows)), ROWS: table_text(acc.rows).encode("utf-8")}, acc


def write(repository: Path, manuscript: Path, data: Path | None = None) -> tuple[list[Path], Accessions]:
    """Write the full list and the table's rows into the manuscript."""
    texts, acc = written(repository, data)
    paths = []
    for rel, data_ in texts.items():
        path = Path(manuscript) / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(data_)
        paths.append(path)
    return paths, acc


def check(repository: Path, manuscript: Path, data: Path | None = None) -> list[str]:
    """Each of the two files that is missing or is not, byte for byte, what the manifests and item tables give."""
    texts, _ = written(repository, data)
    out = []
    for rel, data_ in texts.items():
        path = Path(manuscript) / rel
        if not path.exists():
            out.append(f"{path}: not written (`idtrack-repro paper accessions --to`)")
        elif path.read_bytes() != data_:
            out.append(f"{path}: not what `idtrack-repro paper accessions --to` writes from the manifests and the "
                       "item tables")
    return out
