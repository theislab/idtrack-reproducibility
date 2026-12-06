"""Where the experiment reads and writes.

- The data root (read): the configuration's `truth/homo_sapiens/` (HGNC's complete set and withdrawn file, NCBI's
  gene_info and gene_history) and `families/d/inputs/` (the marker databases, Ensembl's release dates).
- The store (written): `$IDTRACK_KNOWLEDGE_STORE`, else the configuration's `experiments` location's `knowledge/`:
  `raw/` (every fetched file as fetched, `raw/index.tsv`), `tables/` (parsed entries and truths), `updaters/` (the
  symbol updaters' answers), `answers/<idtrack version>/` (IDTrack's answers), `scores/<idtrack version>/`.

**The committee's file of the target release** (`hgnc_target_name`): HGNC's quarterly complete set dated first after
the month of the target release (`target.py`; the month is the one Ensembl names the release's archive site by,
`harness.fetch_tables.ARCHIVE`), read from the archive's listing kept in `raw/` (`HGNC_LISTING`): its Ensembl column
names the target release's genes, where today's file names some genes by ids made after it.
"""
import datetime
import json
import os
import re

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.harness import fetch_tables as FT
from idtrack_reproducibility.target import TARGET

HGNC_LISTING = "hgnc_quarterly_listing.json"  # the archive's listing of its quarterly files (Google Cloud Storage)
HGNC_QUARTERLY = "hgnc/archive/archive/quarterly/tsv/"


def root():
    return CFG.get().root


def truth(*parts):
    return os.path.join(CFG.get().truth, "homo_sapiens", *parts)


def d_inputs(*parts):
    return os.path.join(CFG.get().families, "d", "inputs", *parts)


def store(*parts):
    base = os.environ.get("IDTRACK_KNOWLEDGE_STORE") or os.path.join(CFG.get().experiments, "knowledge")
    return os.path.join(base, *parts)


def raw(*parts):
    return store("raw", *parts)


def tables(*parts):
    return store("tables", *parts)


def updaters(*parts):
    return store("updaters", *parts)


def answers(version, *parts):
    return store("answers", version, *parts)


def scores(version, *parts):
    return store("scores", version, *parts)


def release_month(release):
    """The first day of the month Ensembl names the release's archive site by (`jun2026`)."""
    return datetime.datetime.strptime(FT.ARCHIVE[release], "%b%Y").date()


def month_after(release):
    """The first day of the month after the month Ensembl names the release's archive site by (`jun2026`)."""
    d = release_month(release)
    return datetime.date(d.year + d.month // 12, d.month % 12 + 1, 1)


def hgnc_target_name(listing=None, release=TARGET):
    """The name of HGNC's quarterly complete set dated first on or after `month_after(release)`, from the archive's
    listing (`raw/<HGNC_LISTING>`, or the parsed `listing`); None when the listing is not stored."""
    if listing is None:
        if not os.path.exists(raw(HGNC_LISTING)):
            return None
        listing = json.load(open(raw(HGNC_LISTING)))
    after = month_after(release)
    dated = []
    for it in listing.get("items", ()):
        m = re.fullmatch(re.escape(HGNC_QUARTERLY) + r"(hgnc_complete_set_(\d{4}-\d\d-\d\d)\.txt)", it["name"])
        if m and datetime.date.fromisoformat(m.group(2)) >= after:
            dated.append((m.group(2), m.group(1)))
    if not dated:
        raise SystemExit(f"no quarterly file of HGNC dated on or after {after} in {HGNC_LISTING}")
    return min(dated)[1]


def hgnc_target_path():
    """The stored file of `hgnc_target_name` in `raw/`."""
    name = hgnc_target_name()
    if not name:
        raise SystemExit(f"{raw(HGNC_LISTING)} is not stored: run the step `knowledge:fetch`")
    return raw(name)


HGNC_CURRENT = ("hgnc", "hgnc_complete_set.txt")
HGNC_WITHDRAWN = ("hgnc", "withdrawn.txt")
NCBI_GENE_INFO = ("ncbi", "Homo_sapiens.gene_info.gz")
NCBI_GENE_HISTORY = ("ncbi", "gene_history.tsv.gz")
