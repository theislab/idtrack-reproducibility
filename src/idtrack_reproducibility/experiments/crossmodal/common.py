"""What every task of the crossmodal experiment shares: where its files are, the authorities' and Ensembl's tables as
readers, the kinds of identifier string, the coalesced route, and the one rule that scores one answer.

**Files.** The store is `<experiments>/crossmodal/` (`$IDTRACK_CROSSMODAL_STORE` overrides it): `raw/<task>/` (every
file a task fetched, as fetched, with its `index.tsv`), `tables/<task>/` (units and truths), `routes/<task>.tsv.gz`
(the answers of the routes that read no IDTrack), `queries/<task>.tsv.gz` (what the task asks IDTrack),
`answers/<label>/` (IDTrack's answers), `scores/<label>/`. Another experiment's store is read where it lies:
`$IDTRACK_CROSSMODAL_<NAME>_STORE`, else `<experiments>/<name>/`.

**Units** (`tables/<task>/units.tsv.gz`), one row per unit, with at least `UNIT_COLUMNS`: the task, the table read
(a cohort, a platform, a library, a deposit, a version), the row within the table, the unit of the fold (the
identifier string, or the row's key where a row has several identifiers) and its half, the cluster of the bootstrap
(the unit of independence), the organism and the release of the target genes, the row's identifier as written with
its database (`id_db`), its form (`id_kind`, from `kind()`), its record status at its database (`id_status`: `live`,
`replaced`, `secondary`, `withdrawn`, `deleted`, `unknown`), the row's name, and the truth: the target genes it names
(`truth`), its status (`decided`, `none` where the truth says no gene, `undecided`), what made it (`truth_by`:
`sequence`, `place`, `data`, `record`) and the genes at the same place (`near`, where the truth is place or sequence).

**Routes** (`routes/<task>.tsv.gz`): `task`, `table`, `row`, `route`, `answer` (target genes, `|`-joined), `via`
(for a coalesced route: the source that answered). **Queries** (`queries/<task>.tsv.gz`): `task`, `table`, `row`,
`reading`, `organism`, `string`, `from_release` (empty: undated; `self`: the release IDTrack finds for the list of the
same task, table and reading), `to_release`, `from_database`, `bridges` (1: inferred links allowed; 0: recorded only), and optionally `member` (a
row that asks several strings, the members of a protein group: the first member in this order that IDTrack answers is
the row's answer, as for every other route of such a row).
"""
import csv
import gzip
import io
import math
import os
import re

import numpy as np
import pandas as pd

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FOLD
from idtrack_reproducibility.target import TARGET

NAME = "crossmodal"
HERE = os.path.dirname(os.path.abspath(__file__))
UNIT_COLUMNS = ("task", "table", "row", "unit", "fold", "cluster", "organism", "target_release", "id", "id_db",
                "id_kind", "id_status", "name", "truth", "truth_status", "truth_by", "near")
ROUTE_COLUMNS = ("task", "table", "row", "route", "answer", "via")
QUERY_COLUMNS = ("task", "table", "row", "reading", "organism", "string", "from_release", "to_release",
                 "from_database", "bridges")
TAXON = {"homo_sapiens": "9606", "mus_musculus": "10090", "sus_scrofa": "9823", "macaca_mulatta": "9544",
         "macaca_fascicularis": "9541"}
NCBI_INFO = {"homo_sapiens": "Homo_sapiens.gene_info.gz", "mus_musculus": "Mus_musculus.gene_info.gz",
             "sus_scrofa": "Sus_scrofa.gene_info.gz", "macaca_mulatta": "Macaca_mulatta.gene_info.gz",
             "macaca_fascicularis": "Macaca_fascicularis.gene_info.gz"}


# --- places ------------------------------------------------------------------------------------------------------


def store(*parts):
    base = os.environ.get("IDTRACK_CROSSMODAL_STORE") or os.path.join(CFG.get().experiments, NAME)
    return os.path.join(base, *parts)


def raw(task, *parts):
    return store("raw", task, *parts)


def tables(task, *parts):
    return store("tables", task, *parts)


def routes_file(task):
    return store("routes", f"{task}.tsv.gz")


def queries_file(task):
    return store("queries", f"{task}.tsv.gz")


def answers(label, *parts):
    return store("answers", label, *parts)


def scores(label, *parts):
    return store("scores", label, *parts)


def other_store(name, *parts):
    """Another experiment's store, read where it lies (never written)."""
    base = os.environ.get(f"IDTRACK_CROSSMODAL_{name.upper()}_STORE") or os.path.join(CFG.get().experiments, name)
    return os.path.join(base, *parts)


def truth(organism, *parts):
    """The data root's truth folder of an organism (Ensembl's and the authorities' files; read only)."""
    return os.path.join(CFG.get().truth, organism, *parts)


def ensure_dir(path):
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    return path


# --- tables ------------------------------------------------------------------------------------------------------


def open_text(path):
    if path.endswith(".gz"):
        return io.TextIOWrapper(gzip.open(path, "rb"), encoding="utf-8", errors="replace")
    return open(path, encoding="utf-8", errors="replace")


def read_tsv(path, **kw):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, **kw)


def write_tsv(df, path, columns=None):
    """Write a table atomically (gzip by the name, with no time in the gzip header, so that the same table is the same
    bytes whenever it is written), with `columns` first where given."""
    ensure_dir(path)
    if columns:
        missing = [c for c in columns if c not in df.columns]
        if missing:
            raise ValueError(f"{path}: missing columns {missing}")
        df = df[list(columns) + [c for c in df.columns if c not in columns]]
    tmp = path + ".tmp"
    df.to_csv(tmp, sep="\t", index=False,
              compression={"method": "gzip", "mtime": 0} if path.endswith(".gz") else None,
              quoting=csv.QUOTE_MINIMAL, lineterminator="\n")
    os.replace(tmp, path)
    return path


def join(genes):
    return "|".join(sorted({g for g in genes if g}))


def split(text):
    return frozenset(x for x in text.split("|") if x) if isinstance(text, str) and text else frozenset()


def base(ensembl_id):
    return ensembl_id.split(".")[0] if isinstance(ensembl_id, str) else ensembl_id


def fold_of(unit):
    return FOLD.fold_or_none(unit)


# --- the three halves --------------------------------------------------------------------------------------------

IDT_ROLES = ("idtrack", "idtrack_dated", "idtrack_recorded", "idtrack_extra")
"""The roles of IDTrack's readings: every route of these roles uses an answer of IDTrack."""


def half_masks(df, unit="unit", fold="fold"):
    """({half: a boolean mask of `df`'s rows} for `fold.HALVES`, the mask of the rows left out as seen), by
    `fold.halves` (the one way of splitting, applied once to the whole table): the open half; the sealed half without
    the experiment's units seen before the freeze; both. A row without a unit (`fold` = `none`) is of no half. A
    summary takes its cell's rows under a half's mask, and counts the units its cell leaves out under the second: the
    rows `fold.halves` leaves out as seen, those of no half whose unit is on the list of what was seen. In the exercise
    `split` a row of a unit sealed as the fold was drawn is withheld, of no half and not left out as seen: the number of
    withheld units is printed by `fold.halves`, never written in a table."""
    units, folds = df[unit].to_numpy(), df[fold].to_numpy()
    idx = [i for i in range(len(df)) if folds[i] != "none"]
    out = {}
    for half, rows, _left in FOLD.halves(idx, NAME, lambda i: units[i], lambda i: folds[i]):
        m = np.zeros(len(df), dtype=bool)
        m[rows] = True
        out[half] = m
    gone = FOLD.seen(NAME)
    split = FOLD.exercise() == "split"
    left = np.zeros(len(df), dtype=bool)
    for i in (i for i in idx if not out["both"][i]):
        withheld = split and (folds[i] == FOLD.WITHHELD or FOLD.drawn(str(units[i])) == "sealed")
        left[i] = units[i] in gone and not withheld
    return out, left


def left_out(df, cell, left, unit="unit"):
    """The units of a cell (a boolean mask of `df`) left out of its sealed half and both as seen (`half_masks`)."""
    return int(df.loc[cell & left, unit].nunique())


def held(half, organisms=()):
    """Whether a summary row of IDTrack's readings on `half` lies in the sealed twin (`fold.held_out`): the sealed
    half and both always; the open half too where the row's units include an organism nothing was developed on."""
    return any(FOLD.held_out(half, o) for o in organisms) if len(organisms) else FOLD.held_out(half)


def split_sealed(df, sealed_route, half="half", organisms=None):
    """(the published rows, the sealed twin's rows) of a summary: a row goes to the twin where `sealed_route` (a
    boolean mask: the row rests on a sealed route, `sealed_mask`) holds and `held` holds of its half and its organisms
    (`organisms`: a sequence aligned with the rows, each the organisms of the row's units, `;`-joined; None where every
    unit's organism was developed on)."""
    orgs = [""] * len(df) if organisms is None else list(organisms)
    sealed = np.array([bool(u) and held(h, [o for o in str(g).split(";") if o])
                       for u, h, g in zip(sealed_route, df[half], orgs)], dtype=bool)
    return df[~sealed], df[sealed]


def organisms_of(units, key="table"):
    """{a value of `key` and `all`: the organisms of its units, `;`-joined}: the organisms a summary's cell reads."""
    out = {k: ";".join(sorted(set(g))) for k, g in units.groupby(key)["organism"]}
    out["all"] = ";".join(sorted(set(units["organism"])))
    return out


def sealed_twin(path):
    """The sealed twin of a summary's path: `<name>_sealed.<ext>` beside it."""
    for ext in (".tsv.gz", ".tsv", ".txt"):
        if path.endswith(ext):
            return path[:-len(ext)] + "_sealed" + ext
    raise ValueError(path)


def write_halves(df, path, sealed_route, half="half", organisms=None):
    """Write a summary of the three halves as two files: the published one (`path`) and its sealed twin
    (`sealed_twin(path)`), in the same columns (`split_sealed`)."""
    if df.empty:
        write_tsv(df, path)
        write_tsv(df, sealed_twin(path))
        return df, df
    pub, sealed = split_sealed(df, sealed_route, half, organisms)
    write_tsv(pub, path)
    write_tsv(sealed, sealed_twin(path))
    return pub, sealed


# --- the design: routes, roles, coalesced orders -----------------------------------------------------------------


def design():
    """`design.tsv` of the experiment's folder: one row per (task, route): its role, the sources of a coalesced route
    in their order (`order`, `>`-joined), and what it is."""
    return read_tsv(os.path.join(HERE, "design.tsv"), comment="#")


def roles(task):
    d = design()
    d = d[d["task"] == task]
    return dict(zip(d["route"], d["role"]))


def order(task, route):
    """The sources of a coalesced route, in the order fixed in `design.tsv`."""
    d = design()
    row = d[(d["task"] == task) & (d["route"] == route)]
    if row.empty or not row.iloc[0]["order"]:
        raise KeyError(f"no order for {task}:{route} in design.tsv")
    return row.iloc[0]["order"].split(">")


TRIED_IN_TURN = {"network:current_version": ("network", "ensembl")}
"""The routes outside the coalesced roles that try two sources in turn, with them (`network/routes.py`:
`current_version` reads the network's alias file of its newest version, else the proteins' ids as translations in
Ensembl's table of the target)."""


def route_sources():
    """{`<task>:<route>`: the sources the route draws on} from `design.tsv` (`experiments/composed.py`): IDTrack's
    roles draw on IDTrack; a coalesced route on the routes of its `order`, each one source, tried in turn; a route of
    `TRIED_IN_TURN` on its sources; every other route on its one source (named by the route)."""
    d = design()
    out = {f"{t}:{r}": ("idtrack",) if ro in IDT_ROLES else tuple(o.split(">")) if o else (r,)
           for t, r, ro, o in zip(d["task"], d["route"], d["role"], d["order"])}
    return {**out, **{k: v for k, v in TRIED_IN_TURN.items() if k in out}}


ROUTE_SOURCES = route_sources()
"""The sources of every task's routes, keyed `<task>:<route>`: the coalesced routes (roles `coalesced` and
`coalesced_other`) are composed."""


def sealed(task, route):
    """Whether a task's route has its rows on held-out units in the sealed twins: IDTrack's or composed
    (`experiments/composed.py`)."""
    return CO.sealed(ROUTE_SOURCES, f"{task}:{route}")


def sealed_mask(df, task, route="route"):
    """A boolean mask of the rows of a summary of `task` that rest on a sealed route (`sealed`) in the column
    `route`."""
    if not len(df):
        return np.zeros(0, dtype=bool)
    return np.array([bool(r) and sealed(task, r) for r in df[route]], dtype=bool)


def coalesce(sources, names):
    """Per row, the first source in `names` that names a gene: (answers, via). `sources[name]` is a list of gene sets
    (one per row, all of one length)."""
    n = len(sources[names[0]])
    ans, via = [], []
    for i in range(n):
        for name in names:
            s = sources[name][i]
            if s:
                ans.append(frozenset(s))
                via.append(name)
                break
        else:
            ans.append(frozenset())
            via.append("")
    return ans, via


def route_rows(task, table, rows, route, answers_, via=None):
    """Rows of the routes table for one route over a table's rows."""
    via = via or [""] * len(rows)
    return pd.DataFrame({"task": task, "table": table, "row": list(rows), "route": route,
                         "answer": [join(a) for a in answers_], "via": via})


# --- kinds of identifier string ----------------------------------------------------------------------------------

KINDS = [  # (kind, pattern): the first that matches the whole string; read by the package where `READ` says so
    ("ensembl_gene", r"ENS[A-Z]*G\d{11}(\.\d+)?"),
    ("ensembl_transcript", r"ENS[A-Z]*T\d{11}(\.\d+)?"),
    ("ensembl_protein", r"ENS[A-Z]*P\d{11}(\.\d+)?"),
    ("string_protein", r"\d+\.ENS[A-Z]*P\d{11}"),
    ("uniprot_header", r"(sp|tr)\|[A-Z0-9]+(-\d+)?\|\S+"),
    ("uniprot_isoform", r"([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})-\d+"),
    ("uniprot", r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}"),
    ("ipi", r"IPI\d{8}(\.\d+)?"),
    ("refseq", r"(NM|NR|XM|XR|NP|XP)_\d+(\.\d+)?"),
    ("probe_set", r"\d+(_[a-z])?(_[a-z])?_at|AFFX-\S+|ILMN_\d+|A_\d+_P\d+"),
    ("ncbi_gene", r"\d+"),
    ("empty", r"|NA|nan|-|\?"),
]
_KIND_RE = [(k, re.compile(f"(?:{p})\\Z")) for k, p in KINDS]
# The kinds of string IDTrack reads as written (the version under test): those its graph holds (Ensembl's stable ids, the external
# databases Ensembl attaches: NCBI gene ids, UniProt and RefSeq accessions, names). An isoform accession, a FASTA
# header, a STRING protein name (taxon prefixed), an IPI accession and a probe-set id are not identifiers of the graph.
READ = {"ensembl_gene", "ensembl_transcript", "ensembl_protein", "uniprot", "refseq", "ncbi_gene", "name"}


def kind(s):
    """The kind of an identifier string, by the schemes' patterns; `name` for any other non-empty string."""
    s = "" if s is None else str(s).strip()
    for k, rx in _KIND_RE:
        if rx.match(s):
            return k
    return "name"


# --- the authorities' tables -------------------------------------------------------------------------------------


class Ncbi:
    """NCBI Gene of the data root's truth folder for one organism: `gene_info`, `gene_history`, `gene2ensembl`."""

    def __init__(self, organism):
        tax = TAXON[organism]
        info = read_tsv(truth(organism, "ncbi", NCBI_INFO[organism]), usecols=["GeneID", "Symbol", "Synonyms",
                                                                              "dbXrefs", "type_of_gene"])
        self.live = set(info["GeneID"])
        self.symbol = dict(zip(info["GeneID"], info["Symbol"]))
        self.type = dict(zip(info["GeneID"], info["type_of_gene"]))
        self.info_ensembl = {}
        for gid, x in zip(info["GeneID"], info["dbXrefs"]):
            ens = {p.split(":", 1)[1] for p in x.split("|") if p.startswith("Ensembl:")}
            if ens:
                self.info_ensembl[gid] = frozenset(ens)
        self.by_symbol, self.by_synonym = {}, {}
        for gid, sym, syn in zip(info["GeneID"], info["Symbol"], info["Synonyms"]):
            self.by_symbol.setdefault(sym, set()).add(gid)
            for s in syn.split("|"):
                if s and s != "-":
                    self.by_synonym.setdefault(s, set()).add(gid)
        hist = read_tsv(truth(organism, "ncbi", "gene_history.tsv.gz"))
        hist = hist[hist["#tax_id"] == tax]
        self.next = dict(zip(hist["Discontinued_GeneID"], hist["GeneID"]))
        g2e = read_tsv(truth(organism, "ncbi", "gene2ensembl.tsv.gz"), usecols=["#tax_id", "GeneID",
                                                                               "Ensembl_gene_identifier"])
        g2e = g2e[g2e["#tax_id"] == tax]
        self.g2e = {k: frozenset(base(x) for x in v) for k, v in
                    g2e.groupby("GeneID")["Ensembl_gene_identifier"].agg(set).items()}

    def follow(self, gid):
        """(current GeneID or None, status): `live`, `replaced` (followed to a live id), `withdrawn`, `unknown`."""
        gid = str(gid).strip()
        if gid in self.live:
            return gid, "live"
        cur, seen = gid, set()
        while cur not in self.live:
            if cur in seen or cur not in self.next:
                return None, "unknown" if cur == gid else "withdrawn"
            seen.add(cur)
            cur = self.next[cur]
            if cur == "-":
                return None, "withdrawn"
        return cur, "replaced"

    def record(self, gid):
        """NCBI's own record: the id followed through `gene_history`, then its pairs in `gene2ensembl`."""
        cur, _ = self.follow(gid)
        return self.g2e.get(cur, frozenset()) if cur else frozenset()


class Committee:
    """The nomenclature committee's current table (HGNC; MGI for mouse; VGNC for the other mammals): approved symbol,
    else the one record with it as a previous symbol, else the one record with it as an alias, to its Ensembl gene
    (the committee's own checker as the careful symbol route)."""

    def __init__(self, organism):
        self.approved, self.prev, self.alias = {}, {}, {}
        if organism == "homo_sapiens":
            h = read_tsv(truth(organism, "hgnc", "hgnc_complete_set.txt"))
            h = h[h["status"] == "Approved"]
            rows = zip(h["symbol"], h["prev_symbol"], h["alias_symbol"], h["ensembl_gene_id"])
            sep = "|"
        elif organism == "mus_musculus":
            m = read_tsv(truth(organism, "mgi", "MRK_List2.rpt"))
            m = m[m["Marker Type"] == "Gene"] if "Marker Type" in m.columns else m
            ens = read_tsv(truth(organism, "mgi", "MRK_ENSEMBL.rpt"), header=None)
            mgi_ens = dict(zip(ens[0], ens[5])) if ens.shape[1] > 5 else {}
            rows = ((s, "", syn, mgi_ens.get(a, "")) for s, syn, a in
                    zip(m["Marker Symbol"], m.get("Marker Synonyms (pipe-separated)", [""] * len(m)),
                        m["MGI Accession ID"]))
            sep = "|"
        else:
            p = truth(organism, "vgnc")
            files = [f for f in os.listdir(p)] if os.path.isdir(p) else []
            if not files:
                return
            v = read_tsv(os.path.join(p, files[0]))
            v = v[v["status"].str.contains("Approved")] if "status" in v.columns else v
            rows = zip(v["symbol"], v.get("prev_symbol", [""] * len(v)), v.get("alias_symbol", [""] * len(v)),
                       v.get("ensembl_gene_id", [""] * len(v)))
            sep = "|"
        for sym, prev, alias, ens in rows:
            e = base(ens) if ens else ""
            self.approved[sym] = frozenset([e]) if e else frozenset()
            for col, d in ((prev, self.prev), (alias, self.alias)):
                for x in (col or "").split(sep):
                    if x:
                        d.setdefault(x, []).append(e)

    def checker(self, sym):
        if sym in self.approved:
            return self.approved[sym]
        for d in (self.prev, self.alias):
            if sym in d and len(d[sym]) == 1:
                return frozenset([d[sym][0]]) if d[sym][0] else frozenset()
        return frozenset()


def ensembl_genes(organism, release, primary=True):
    """Ensembl's gene table of a release (the GTF's genes): `gene_id`, `gene_name`, `gene_biotype`, place."""
    g = read_tsv(truth(organism, "gtf", f"genes_{release}.tsv.gz"))
    if primary and "region" in g.columns:
        g = g[g["region"] == "primary"]
    return g


def primary_genes(organism, release=TARGET):
    """The genes of a release's primary assembly (`ensembl_genes`): the target genes of every task joined to the target
    release (`<task>.routes.target_genes`)."""
    return frozenset(ensembl_genes(organism, release)["gene_id"])


def cut(answer, genes):
    """An answer (genes, `|`-joined) cut to a task's set of target genes: a gene outside it is no answer."""
    return join(split(answer) & genes)


def ensembl_names(organism, release):
    """{gene name of a release: its genes} on the primary assembly."""
    g = ensembl_genes(organism, release)
    return {k: frozenset(v) for k, v in g.groupby("gene_name")["gene_id"].agg(set).items() if k}


def ensembl_xref(organism, release, databases, genes=None):
    """{accession: genes} of a release's own cross-references (Ensembl's core database of that release) for the named
    databases, the accession without its version where it carries one, cut to `genes` where given."""
    out = {}
    with open_text(truth(organism, "core_xref", f"{release}.tsv.gz")) as fh:
        head = fh.readline().rstrip("\n").split("\t")
        i_db, i_acc, i_gene = head.index("db_name"), head.index("acc"), head.index("gene_id")
        dbs = set(databases)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[i_db] not in dbs:
                continue
            g = base(f[i_gene])
            if genes is not None and g not in genes:
                continue
            out.setdefault(f[i_acc], set()).add(g)
    return {k: frozenset(v) for k, v in out.items()}


def uniprot_mapping(organism):
    """UniProt's own mapping file (idmapping_selected) of the truth folder: {accession: (GeneIDs, Ensembl genes)}."""
    out = {}
    with open_text(truth(organism, "uniprot", "idmapping_selected.tab.gz")) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            gids = frozenset(x.strip() for x in f[2].split(";") if x.strip())
            ens = frozenset(base(x.strip()) for x in f[18].split(";") if x.strip()) if len(f) > 18 else frozenset()
            out[f[0]] = (gids, ens)
    return out


# --- the one rule that scores one answer -------------------------------------------------------------------------

CLASSES = ("right", "tie", "another", "indeterminate", "unjudged", "none", "rightly_none", "answered_none")


def verdict(answer, truth_genes, status, near=frozenset()):
    """The class of one answer (a set of target genes) against a unit's truth.

    - truth `undecided`: no class (None): the unit is counted apart;
    - truth `none` (the truth names no gene): `rightly_none` when unanswered, else `answered_none`;
    - else: `none` when unanswered; `right` when every answered gene is a truth gene; `tie` when several genes are
      answered and one of them is a truth gene; `another` otherwise (`another_near` when every answered gene lies at
      the truth's place: the caller reads `near`).
    """
    if status == "undecided":
        return None
    if status == "none":
        return "rightly_none" if not answer else "answered_none"
    if not answer:
        return "none"
    if answer <= truth_genes:
        return "right"
    if answer & truth_genes:
        return "tie"
    return "another"


def wilson(k, n, z=1.959963984540054):
    """The Wilson interval of a share k/n: (low, high); (nan, nan) for n = 0."""
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return max(0.0, c - h), min(1.0, c + h)
