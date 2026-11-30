"""The real cases the figures' illustrations draw (docs/paper.md, "The cases of the illustrations").

An illustration of the paper draws real things: rows of two deposited gene lists, a gene's entries through Ensembl's
releases, gene models at two releases with the molecules counted on them. Each is read once from the stored tables
and from a graph through IDTrack, and written with where it was read into `cases.json` beside this module; the
figures read that file alone (`load`), so that they draw without the data root and without a graph, and never draw an
identifier, a name, a release or a count that the file does not hold.

    idtrack-repro paper cases --data <data root> --graph <graph file of the organism>

What is chosen by hand is named here and nowhere else (`PAGE`, `LOCI`, `STATEMENTS`): which series and which gene
the worked example of Figure 1 opens on, which genes Figures 2 and 4 draw. Everything drawn of them is read:

- `page`: two samples of one public series whose gene lists are of two releases (the experiment `survey`): the
  rows of the older list around the gene, the same rows of the newer list, how each row joins by gene id and by
  name, and the same counts over the whole lists;
- `threads`: for each gene of the page that the illustration follows, its versioned id and its names at every
  release of the shelf, as IDTrack reads them from the graph; the release at which a name first stands on another
  gene; the path of the gene's name from the older list's release to the release asked;
- `entry`: the gene's entry at the release asked: its ids in other databases, its place;
- `loci`: gene models of two releases of one assembly with the molecules of one library on them, and what each
  route of joining does with those molecules (the experiment `recount`, open half);
- `statements`: for one old gene id, the four kinds of statement an answer can rest on, each read at the release
  asked: Ensembl's gene record, the genes that hold the old gene's transcripts, the gene at its place, the records
  of other databases that were its own.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any

__all__ = ["FILE", "LOCI", "PAGE", "SHELF", "STATEMENTS", "collect", "load", "write"]

FILE = Path(__file__).with_name("cases.json")
"""The stored cases."""
SHELF = (74, 115)
"""The releases the cases are read at (the shelf of Figure 1)."""
PAGE = {"series": "GSE139249", "gene": "ENSG00000204628", "before": 2, "after": 5}
"""Figure 1's worked example: the series, the gene its text opens on, and the window of rows around the gene in the
older list (so many before it, so many after it)."""
FOLLOWED = 3
"""How many rows of the page are followed as threads: the gene, and the rows whose name stands on another gene."""
LOCI = {"library": "pbmc_1k_v3", "alignment": "genome_sjunion", "rule": "exon50", "a": 93, "b": 115,
        "assembly": "GRCh38",
        "genes": (("renamed", "ENSG00000104964"), ("new_id", "ENSG00000148362"), ("id_kept", "ENSG00000181126"))}
"""Figure 2's loci: the library and the two releases of the recount, and one detected gene of the open half for each
of three things that happen to a gene between two releases (chosen for gene models short enough to draw)."""
ROUTES = ("exact_id", "exact_symbol", "idtrack", "overlap")
STATEMENTS = {"gene": "ENSG00000112096", "a": 93, "b": 115}
"""Figure 4's worked example: one gene id of release a, asked at release b."""
NAME_DATABASES = ("HGNC Symbol", "Clone_based_ensembl_gene", "Clone_based_vega_gene", "Vega gene")
"""The databases a gene's display name is read from, in this order."""
KEYS = (("NCBI gene", "EntrezGene"), ("symbol", "HGNC Symbol"), ("UniProt", "Uniprot/SWISSPROT"))
"""The records of other databases that an entry shows: the words and the graph's database."""


def load() -> dict[str, Any] | None:
    """The stored cases, or None where the file is not there (an illustration then says what it awaits)."""
    if not FILE.is_file():
        return None
    with open(FILE, encoding="utf-8") as fh:
        return json.load(fh)


def _rows(path: Path) -> list[list[str]]:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return [line.rstrip("\n").split("\t") for line in fh]


def _page(data: Path) -> dict[str, Any]:
    survey = data / "experiments" / "survey"
    with open(survey / "records" / "summary.json", encoding="utf-8") as fh:
        pairs = json.load(fh)["dating"]["within_series"]["disagreeing"]
    pair = [p for p in pairs if p["series"] == PAGE["series"]][0]
    older, newer = pair["lists"][0], pair["lists"][-1]
    stated = {}
    with open(survey / "records" / "stated.jsonl", encoding="utf-8") as fh:
        for line in fh:
            record = json.loads(line)
            if record["accession"] == PAGE["series"]:
                stated = {"assemblies": sorted(record["assemblies"]), "releases": sorted(record["releases"]),
                          "stated": bool(record["stated"])}
    lists = []
    for name, low, high in (older, newer):
        rel = f"experiments/survey/raw/{name}"
        rows = _rows(data / rel)
        lists.append({"file": rel, "sample": name.split("/")[0], "rows": len(rows), "low": low, "high": high,
                      "_rows": rows})
    a, b = lists[0]["_rows"], lists[1]["_rows"]
    at = [i for i, r in enumerate(a) if r[0] == PAGE["gene"]][0]
    window = range(at - PAGE["before"], at + PAGE["after"] + 1)
    b_line = {r[0]: i for i, r in enumerate(b)}
    b_named: dict[str, list[str]] = {}
    for r in b:
        b_named.setdefault(r[1], []).append(r[0])
    a_named: dict[str, list[str]] = {}
    for r in a:
        a_named.setdefault(r[1], []).append(r[0])
    out_rows = []
    for i in window:
        gene, name = a[i][0], a[i][1]
        j = b_line.get(gene)
        partners = b_named.get(name, [])
        by_name = "lost" if not partners else ("right" if partners == [gene] else "another")
        out_rows.append({"gene": gene, "older": {"line": i + 1, "name": name},
                         "newer": {"line": j + 1, "name": b[j][1]} if j is not None else None,
                         "by_id": "right" if j is not None else "lost", "by_name": by_name,
                         "name_goes_to": partners[0] if by_name == "another" else None})
    ids_a, ids_b = {r[0]: r[1] for r in a}, {r[0]: r[1] for r in b}
    shared = [g for g in ids_a if g in ids_b]
    whole = {"shared_ids": len(shared), "shared_ids_two_names": sum(ids_a[g] != ids_b[g] for g in shared),
             "names_on_two_ids": sum(1 for n, g in a_named.items()
                                     if len(g) == 1 and len(b_named.get(n, ())) == 1 and b_named[n] != g)}
    for entry in lists:
        del entry["_rows"]
    return {"series": PAGE["series"], "gene": PAGE["gene"], "organism": pair["organism"], "lists": lists,
            "stated": stated, "rows": out_rows, "whole": whole,
            "read_from": ["experiments/survey/records/summary.json: dating.within_series.disagreeing",
                          "experiments/survey/records/stated.jsonl", lists[0]["file"], lists[1]["file"]]}


def _name(api, gene: str, release: int) -> str | None:
    found: dict[str, str] = {}
    for match in api.names_of(gene, release):
        if not match.synonym:
            found.setdefault(match.database, match.name)
    for database in NAME_DATABASES:
        if database in found:
            return found[database]
    return None


def _thread(api, gene: str) -> dict[str, Any]:
    """A gene id at every release of the shelf: its versioned id and its name, as runs of releases."""
    versions: list[list[Any]] = []
    names: list[list[Any]] = []
    for release in range(SHELF[0], SHELF[1] + 1):
        try:
            targets = api.convert(gene, from_release=release, to_release=release).targets("best")
        except Exception:  # noqa: BLE001  the id is not listed at this release
            targets = ()
        own = [t for t in targets if t.split(".")[0] == gene]
        if not own:
            continue
        name = _name(api, own[0], release)
        for runs, value in ((versions, own[0]), (names, name)):
            if runs and runs[-1][0] == value and runs[-1][2] == release - 1:
                runs[-1][2] = release
            else:
                runs.append([value, release, release])
    return {"gene": gene, "versions": versions, "names": names}


def _path(api, identifier: str, a: int, b: int, bridges: bool = True) -> dict[str, Any]:
    result = api.convert(identifier, from_release=a, to_release=b, explain=True, allow_bridges=bridges)
    steps = [{"kind": s.kind, "reason": s.reason, "from": s.source, "to": s.target, "old_release": s.old_release,
              "new_release": s.new_release, "score": s.weight, "databases": list(s.databases)}
             for s in result.path.steps if s.kind != "self_loop"] if result.path else []
    return {"asked": identifier, "read_at": a, "to_release": b, "status": result.status,
            "answer": list(result.targets("best")), "steps": steps}


def _first_on(api, name: str, gene: str) -> int | None:
    """The first release of the shelf at which `name` (not as a synonym) stands on the gene id `gene`."""
    releases = [r for m in api.genes_named(name) if not m.synonym and m.gene.split(".")[0] == gene
                for r in m.releases if SHELF[0] <= r <= SHELF[1]]
    return min(releases) if releases else None


def _entry(api, gene: str, release: int) -> dict[str, Any]:
    out: dict[str, Any] = {"gene": gene, "release": release, "ids": {}}
    for words, database in KEYS:
        try:
            ids, _ = api.gene_to_database(gene, database, release)
        except Exception:  # noqa: BLE001  the database is not attached at this release
            ids = []
        out["ids"][words] = list(ids)
    return out


def _threads(api, page: dict[str, Any]) -> dict[str, Any]:
    low, asked = page["lists"][0]["high"], SHELF[1]
    newer = page["lists"][1]["high"]
    swapped = [r for r in page["rows"] if r["by_name"] == "another"]
    follow = [page["gene"]] + [r["gene"] for r in swapped][:FOLLOWED - 1]
    threads = {gene: _thread(api, gene) for gene in follow}
    row = {r["gene"]: r for r in page["rows"]}
    name = row[page["gene"]]["older"]["name"]
    path = _path(api, name, low, asked)
    undated = _path(api, name, asked, asked)
    passes = []
    for r in swapped:
        other = r["name_goes_to"]
        passes.append({"name": r["older"]["name"], "from": r["gene"], "to": other,
                       "release": _first_on(api, r["older"]["name"], other),
                       "read_at_older": _path(api, r["older"]["name"], low, asked)["answer"],
                       "read_at_newer": _path(api, r["older"]["name"], newer, asked)["answer"],
                       "read_undated": list(api.convert(r["older"]["name"], to_release=asked).targets("best"))})
    place = None
    result = api.convert(page["gene"], from_release=asked, to_release=asked, explain=True)
    for node in result.path.nodes:
        for p in getattr(node, "places", ()):
            place = {"region": p.region, "start": p.start, "end": p.end, "strand": p.strand, "assembly": p.assembly}
    entries = [_entry(api, threads[page["gene"]]["versions"][-1][0], asked)]
    older_version = [v for v, first, last in threads[page["gene"]]["versions"] if first <= low <= last][0]
    entries.append(_entry(api, older_version, low))
    description = api.describe()
    dates = api.release_dates()
    years = {str(r): [dates[r].year, dates[r].month] for r in range(SHELF[0], SHELF[1] + 1) if dates.get(r)}
    assemblies = {str(r): a.name for a in description.assemblies for r in a.serves if SHELF[0] <= r <= SHELF[1]}
    return {"threads": threads, "path": path, "undated": undated, "passes": passes, "place": place,
            "entries": entries, "years": years, "assemblies": assemblies,
            "read_from": ["the graph, through IDTrack: API.convert (each id at each release; the paths, with "
                          "explain), API.names_of, API.genes_named, API.gene_to_database, API.release_dates, "
                          "API.describe"]}


def _loci(data: Path) -> dict[str, Any]:
    import pandas as pd

    spec = LOCI
    root = data / "experiments" / "recount"
    rel_truth = (f"experiments/recount/truth/{spec['library']}/{spec['alignment']}/{spec['rule']}/"
                 f"{spec['a']}_{spec['b']}")
    truth = data / rel_truth
    tables = {r: {kind: pd.read_parquet(root / "genes" / spec["assembly"] / f"{r}.{kind}.parquet")
                  for kind in ("genes", "exons", "tx")} for r in (spec["a"], spec["b"])}
    pairs = pd.read_parquet(truth / "table.parquet")
    classes = pd.read_csv(truth / "classes.tsv", sep="\t").set_index("a_gene")
    verdicts = {route: pd.read_csv(truth / f"genes_{route}.tsv", sep="\t").set_index("a_gene") for route in ROUTES}

    def model(release: int, gene: str) -> dict[str, Any] | None:
        genes = tables[release]["genes"]
        found = genes[genes.gene_id == gene]
        if not len(found):
            return None
        g = found.iloc[0]
        exons = tables[release]["exons"]
        exons = exons[exons.gene_id == gene].sort_values("start")
        tx = tables[release]["tx"]
        return {"gene": gene, "version": int(g.gene_version), "name": str(g.gene_name), "biotype": str(g.gene_biotype),
                "region": str(g.seqname), "start": int(g.start), "end": int(g.end), "strand": str(g.strand),
                "exons": [[int(s), int(e)] for s, e in zip(exons.start, exons.end)],
                "transcripts": int((tx.gene_id == gene).sum())}

    cases = []
    for kind, gene in spec["genes"]:
        row = classes.loc[gene]
        if row["fold"] != "open":
            raise ValueError(f"{gene} is of the sealed half: an illustration draws the open half only")
        to = pairs[pairs.a_gene == gene].sort_values("molecules", ascending=False)
        goes = [{"gene": str(b), "molecules": int(n)} for b, n in zip(to.b, to.molecules)]
        held = tables[spec["a"]]["tx"]
        mine = set(held[held.gene_id == gene].transcript_id)
        later = tables[spec["b"]]["tx"]
        holders = later[later.transcript_id.isin(mine)].gene_id.value_counts()
        at_b = [model(spec["b"], g) for g in dict.fromkeys(
            [gene] + [x["gene"] for x in goes if x["gene"].startswith("ENS")])]
        routes = {}
        for route in ROUTES:
            v = verdicts[route].loc[gene]
            routes[route] = {"answer": None if pd.isna(v["answers"]) else str(v["answers"]), "right": int(v["right"]),
                             "another_gene": int(v["another_gene"]), "verdict": str(v["gene_verdict"])}
        cases.append({"kind": kind, "gene": gene, "molecules": int(row["molecules"]),
                      "cell_fraction": float(row["cell_fraction"]), "a": model(spec["a"], gene),
                      "b": [m for m in at_b if m], "goes_to": goes,
                      "transcripts_held": {str(k): int(v) for k, v in holders.items()}, "routes": routes})
    return {"library": spec["library"], "a": spec["a"], "b": spec["b"], "assembly": spec["assembly"], "cases": cases,
            "read_from": [f"{rel_truth}/table.parquet", f"{rel_truth}/classes.tsv",
                          f"{rel_truth}/genes_<route>.tsv",
                          f"experiments/recount/genes/{spec['assembly']}/<release>.genes.parquet, .exons.parquet, "
                          ".tx.parquet"]}


def _statements(api, data: Path) -> dict[str, Any]:
    import pandas as pd

    gene, a, b = STATEMENTS["gene"], STATEMENTS["a"], STATEMENTS["b"]
    root = data / "experiments" / "recount" / "genes" / LOCI["assembly"]
    tx = {r: pd.read_parquet(root / f"{r}.tx.parquet") for r in (a, b)}
    genes = {r: pd.read_parquet(root / f"{r}.genes.parquet").set_index("gene_id") for r in (a, b)}
    record = _path(api, gene, a, b, bridges=False)
    answer = record["answer"][0]
    new = answer.split(".")[0]
    mine = set(tx[a][tx[a].gene_id == gene].transcript_id)
    holders = tx[b][tx[b].transcript_id.isin(mine)].gene_id.value_counts()
    old_version = api.convert(gene, from_release=a, to_release=a).targets("best")[0]

    def place(release: int, g: str) -> dict[str, Any]:
        row = genes[release].loc[g]
        return {"gene": g, "name": str(row.gene_name), "region": str(row.seqname), "start": int(row.start),
                "end": int(row.end), "strand": str(row.strand)}

    old_place, new_place = place(a, gene), place(b, new)
    at_place = genes[b][(genes[b].seqname == old_place["region"]) & (genes[b].strand == old_place["strand"]) &
                        (genes[b].end >= old_place["start"]) & (genes[b].start <= old_place["end"])]
    overlap = {g: int(min(r.end, old_place["end"]) - max(r.start, old_place["start"]) + 1)
               for g, r in at_place.iterrows()}
    return {"gene": gene, "a": a, "b": b, "old": old_version, "answer": answer,
            "record": {"steps": record["steps"]},
            "content": {"transcripts": len(mine), "held_by": {str(k): int(v) for k, v in holders.items()}},
            "place": {"old": old_place, "new": new_place, "bases_of_old": old_place["end"] - old_place["start"] + 1,
                      "covered_by": overlap},
            "keys": {"old": _entry(api, old_version, a)["ids"], "new": _entry(api, answer, b)["ids"]},
            "read_from": ["the graph, through IDTrack: API.convert without inferred links (the record), "
                          "API.gene_to_database (the keys)",
                          f"experiments/recount/genes/{LOCI['assembly']}/<release>.tx.parquet (the transcripts), "
                          ".genes.parquet (the places)"]}


def collect(data: Path, graph: Path) -> dict[str, Any]:
    """Read every case from the data root and the graph."""
    import idtrack

    api = idtrack.API.load(str(graph))
    description = api.describe()
    page = _page(data)
    out = {"idtrack": idtrack.__version__,
           "graph": {"organism": description.organism, "releases": [description.releases[0],
                                                                    description.releases[-1]],
                     "file": Path(graph).name},
           "shelf": list(SHELF), "page": page}
    out.update(_threads(api, page))
    out["loci"] = _loci(data)
    out["statements"] = _statements(api, data)
    return out


def write(data: Path, graph: Path, to: Path = FILE) -> Path:
    """Read every case (`collect`) and store it in `to`."""
    cases = collect(data, graph)
    with open(to, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(cases, fh, indent=1, sort_keys=True, ensure_ascii=False)
        fh.write("\n")
    return to

