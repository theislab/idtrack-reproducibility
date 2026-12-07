"""The real cases the figures' illustrations draw (docs/paper.md, "The stored cases").

An illustration of the paper draws real things: rows of two deposited gene lists, a gene id's lane through Ensembl's
releases with what a reading passes on the way, an identifier of another database read to its gene, gene models at
two releases with the molecules counted on them. Each is read once from the stored tables and from a graph through
IDTrack, and written with where it was read into one file per figure beside this module (`cases_<figure>.json`); a
figure reads its own file alone (`load`), so that it draws without the data root and without a graph, and never draws
an identifier, a name, a release or a count that the file does not hold.

    idtrack-repro paper cases --data <data root> --graph <graph file of the organism> [--figure fig1]

Every file opens with `made_with` (IDTrack's version; the graph's file, organism, releases and content digest) and
`chosen` (what was chosen by hand, in words), and each of its parts names the files it was read from (`read_from`).
What is chosen by hand is named here and nowhere else (`FIG1`, `FIG2`, `FIG4`): which series and gene the worked
example of Figure 1 opens on and which rows its lanes follow, which genes Figures 2 and 4 draw. Everything drawn of
them is read. A case of the sealed half of the development data is refused (`_open`): the fold of a case is the one
of the experiment it is read from (the table's own `fold` column), and a gene id whose lane Figure 1 follows is of
the open half by the fold of the experiment `record` (`FOLD`), the instance's own gene apart (`FIG1["gene"]`: the
series' gene the paper opens on is not a choice of the illustration; the file lists it under `sealed_shown`).

A figure adds its cases by one function `_<figure>(api, data)` registered in `COLLECTORS`.
"""
from __future__ import annotations

import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments.survey import case as SURVEY_CASE
from idtrack_reproducibility.target import TARGET

__all__ = ["COLLECTORS", "FIG1", "FIG2", "FIG4", "REPOSITORY", "SHELF", "collect", "file", "load", "write"]

REPOSITORY = Path(__file__).resolve().parents[3]
"""This repository: where an experiment's published tables name the label of IDTrack's version (`sources.label`)."""

SHELF = (74, TARGET)
"""The releases the cases of Figure 1 are read at (the shelf): the oldest shown, and the target release."""
FIG1 = {
    "series": SURVEY_CASE.SERIES, "gene": "ENSG00000204628", "before": 2, "after": 5,
    "groups": (
        ("two_names", "one gene, two names", "name", ("ENSG00000204628",)),
        ("two_genes", "one name, two genes", "name", ("MEG8",)),
        ("by_name", "new id, same name", "id", ("ENSG00000183729",)),
        ("ends", "an id ends", "id", ("ENSG00000221961",)),
    ),
    "crossing": {"experiment": "connected", "organism": "homo_sapiens", "families": ("uniprot_unreviewed",
                                                                                      "uniprot_reviewed"),
                 "last": (102, 104), "words": "another database"},
}
"""Figure 1's worked example. The series and the gene its text opens on, with the window of rows around the gene in
the older list (so many before it, so many after it). The groups of lanes under the shelf, each one thing that
happens to a row between its list's release and the release asked, chosen so that each kind occurs once: its key,
its words, whether its rows are read by name or by gene id, and the rows followed (a gene id, or a name that both
lists hold). The identifier of another database is not named: it is the unit of the experiment `connected` that
its report's rule names (among the open half's units of these families that IDTrack carries to the right gene and
whose last attachment was at one of these releases, the one attached at the most releases; among equals the one
whose sequence agrees best with a translation of its gene, then the first by its accession)."""
FOLD = "experiments/record/{organism}/fates_ids.tsv.gz"
"""Where the fold of a gene id is read: the per-id table of the experiment `record` (its unit is the lineage)."""
FIG2 = {"library": "pbmc_1k_v3", "rule": "exon50", "a": 93, "b": TARGET, "assembly": "GRCh38",
        "genes": (("renamed", "ENSG00000104964"), ("new_id", "ENSG00000148362"), ("id_kept", "ENSG00000181126"))}
"""Figure 2's loci: the library, the rule and the two releases of the recount (the pair whose scores the figure's
panels read), and one detected gene of the open half for each of three things that happen to a gene between two
releases (chosen for gene models short enough to draw)."""
LOCI = FIG2
ROUTES = ("exact_id", "exact_symbol", "idtrack", "overlap")
"""The routes whose verdicts the loci carry; IDTrack's genes table is named by the label of its version
(`genes_idtrack_<label>.tsv`)."""
FIG4 = {"gene": "ENSG00000112096", "a": 93, "b": TARGET}
"""Figure 4's worked example: one gene id of release a, asked at release b (the target release)."""
STATEMENTS = FIG4
NAME_DATABASES = ("HGNC Symbol", "Clone_based_ensembl_gene", "Clone_based_vega_gene", "Vega gene")
"""The databases a gene's display name is read from, in this order."""
KEYS = (("NCBI gene", "EntrezGene"), ("symbol", "HGNC Symbol"), ("UniProt", "Uniprot/SWISSPROT"))
"""The records of other databases that an entry shows: the words and the graph's database."""
LEVELS = (("gene", "NCBI gene", "EntrezGene"), ("transcript", "RefSeq", "RefSeq_mRNA"),
          ("protein", "UniProt", "Uniprot/SWISSPROT"))
"""The levels of the open record: the level, the words of the other database shown at it, the graph's database."""


def file(figure: str) -> Path:
    """The stored cases of a figure."""
    return Path(__file__).with_name(f"cases_{figure}.json")


def load(figure: str) -> dict[str, Any] | None:
    """The stored cases of a figure, or None where the file is not there (an illustration then says what it
    awaits)."""
    path = file(figure)
    if not path.is_file():
        return None
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def _open(fold: str, what: str) -> None:
    """Refuse a case of the sealed half."""
    if fold != "open":
        raise ValueError(f"{what} is of the {fold} half: an illustration draws the open half only")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def _rows(path: Path) -> list[list[str]]:
    with gzip.open(path, "rt", encoding="utf-8") as fh:
        return [line.rstrip("\n").split("\t") for line in fh]


def _table(path: Path) -> list[dict[str, str]]:
    import csv

    with (gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else
          open(path, encoding="utf-8", newline="")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _base(node: str) -> str:
    return node.rsplit(".", 1)[0] if node.startswith("ENS") else node


# ---- Figure 1 ---------------------------------------------------------------------------------------------------


def _page(data: Path) -> dict[str, Any]:
    """The two lists of the instance: the window of rows, how each joins, the same over the whole lists, and how
    each list dates itself."""
    survey = data / "experiments" / "survey"
    with open(survey / "records" / "summary_dating.json", encoding="utf-8") as fh:
        within = json.load(fh)["dating"]["within_series"]
    pair = [p for p in within["disagreeing"] if p["series"] == FIG1["series"]][0]
    older, newer = pair["lists"][0], pair["lists"][-1]
    stated = {}
    with open(survey / "records" / "stated.jsonl", encoding="utf-8") as fh:
        for line in fh:
            record = json.loads(line)
            if record["accession"] == FIG1["series"]:
                stated = {"assemblies": sorted(record["assemblies"]), "releases": sorted(record["releases"]),
                          "stated": bool(record["stated"])}
    dated = {}
    with open(survey / "records" / f"series_datings_{pair['organism']}.jsonl", encoding="utf-8") as fh:
        for line in fh:
            record = json.loads(line)
            if record["series"] == FIG1["series"]:
                dated[record["list"]] = record
    lists = []
    for name, low, high in (older, newer):
        rel = f"experiments/survey/raw/{name}"
        rows = _rows(data / rel)
        d = dated[name]
        if (d["ids_band_lo"], d["ids_band_hi"]) != (low, high):
            raise ValueError(f"{name}: the summary and the dating disagree on its releases")
        lists.append({"file": rel, "sha256": _sha256(data / rel), "sample": name.split("/")[0], "rows": len(rows),
                      "low": low, "high": high, "read_at": high, "ids": d["ids_n"],
                      "names_fit": [d["symbols_band_lo"], d["symbols_band_hi"]],
                      "not_found": {str(r): d["ids_n"] - int(d["ids_counts"][str(r)])
                                    for r in range(SHELF[0], SHELF[1] + 1)},
                      "_rows": rows})
    a, b = lists[0]["_rows"], lists[1]["_rows"]
    at = [i for i, r in enumerate(a) if r[0] == FIG1["gene"]][0]
    window = range(at - FIG1["before"], at + FIG1["after"] + 1)
    b_line = {r[0]: i for i, r in enumerate(b)}
    a_named: dict[str, list[str]] = {}
    b_named: dict[str, list[str]] = {}
    for rows, named in ((a, a_named), (b, b_named)):
        for r in rows:
            named.setdefault(r[1], []).append(r[0])

    def by_name(gene: str, name: str) -> str:
        partners = b_named.get(name, [])
        return "lost" if not partners else ("right" if partners == [gene] else "another")

    out_rows = []
    for i in window:
        gene, name = a[i][0], a[i][1]
        j = b_line.get(gene)
        how = by_name(gene, name)
        out_rows.append({"gene": gene, "older": {"line": i + 1, "name": name},
                         "newer": {"line": j + 1, "name": b[j][1]} if j is not None else None,
                         "by_id": "right" if j is not None else "lost", "by_name": how,
                         "name_goes_to": b_named[name][0] if how == "another" else None})
    ids_a, ids_b = {r[0]: r[1] for r in a}, {r[0]: r[1] for r in b}
    shared = [g for g in ids_a if g in ids_b]
    names = [by_name(r[0], r[1]) for r in a]
    # a row that meets another gene id by its name: the id of another row of its own list (another gene), or an id
    # its own list does not hold (a gene id that is new in the newer list)
    another_row = sum(1 for r, how in zip(a, names)
                      if how == "another" and any(g != r[0] and g in ids_a for g in b_named[r[1]]))
    whole = {"shared_ids": len(shared), "older_without_partner": sum(g not in ids_b for g in ids_a),
             "newer_without_partner": sum(g not in ids_a for g in ids_b),
             "shared_ids_two_names": sum(ids_a[g] != ids_b[g] for g in shared),
             "names_on_two_ids": sum(1 for n, g in a_named.items()
                                     if len(g) == 1 and len(b_named.get(n, ())) == 1 and b_named[n] != g),
             "by_name": {how: names.count(how) for how in ("right", "lost", "another")}
             | {"another_row_of_the_older_list": another_row}}
    window_counts = {"rows": len(out_rows), "by_name_right": sum(r["by_name"] == "right" for r in out_rows),
                     "by_id_right": sum(r["by_id"] == "right" for r in out_rows),
                     "first_line": out_rows[0]["older"]["line"], "last_line": out_rows[-1]["older"]["line"]}
    # a series whose lists date to one release: their bands meet (experiments/bands.py)
    series = {"with_several_lists": within["series"], "lists_of_one_release": within["one_release"],
              "lists_of_several_releases": len(within["disagreeing"])}
    return {"series": FIG1["series"], "gene": FIG1["gene"], "organism": pair["organism"], "lists": lists,
            "stated": stated, "rows": out_rows, "window": window_counts, "whole": whole,
            "series_of_the_pilot": series,
            "read_from": ["experiments/survey/records/summary_dating.json: dating.within_series",
                          f"experiments/survey/records/series_datings_{pair['organism']}.jsonl: ids_n, ids_counts, "
                          "ids_band_lo, ids_band_hi, symbols_band_lo, symbols_band_hi of the two lists",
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


def _path(api, identifier: str, a: int, b: int, bridges: bool = True, **how: Any) -> dict[str, Any]:
    result = api.convert(identifier, from_release=a, to_release=b, explain=True,
                         **W.arguments(dict(inference=bridges), W.interface_of(api)), **how)
    steps = [{"kind": s.kind, "reason": s.reason, "from": s.source, "to": s.target, "old_release": s.old_release,
              "new_release": s.new_release, "release": getattr(s, "release", None), "score": s.weight,
              "databases": list(s.databases)}
             for s in result.path.steps if s.kind != "self_loop"] if result.path else []
    return {"asked": identifier, "read_at": a, "to_release": b, "status": result.status,
            "answer": list(result.targets("best")), "steps": steps}


def _kind(path: dict[str, Any], gene: str) -> str:
    """What a reading of a gene id passes on its way: `none` (no gene to answer with), `undecided` (several, none preferred), `inferred` (an inferred
    link), `another_id` (Ensembl's record carries it to another gene id), `version` (new versions only), `same`."""
    reasons = [W.step_reason(s["reason"]) for s in path["steps"]]  # a stored case keeps its tree's words
    if path["status"] != "converted":
        return "none" if W.status(path["status"]) == "unresolved" else "undecided"
    if any(r in W.STEP_REASONS.values() for r in reasons):
        return "inferred"
    if any(_base(x) != gene for x in path["answer"]):
        return "another_id"
    return "version" if "new_version" in reasons else "same"


def _fig1(api, data: Path) -> dict[str, Any]:
    asked = SHELF[1]
    page = _page(data)
    lists = page["lists"]
    rows = [lst.pop("_rows") for lst in lists]
    organism = page["organism"]
    fold = {r["gene_id"]: r["fold"] for r in _table(data / FOLD.format(organism=organism))}
    sealed_shown: list[str] = []

    def open_half(gene: str) -> None:
        if gene == FIG1["gene"]:
            if fold.get(gene) != "open" and gene not in sealed_shown:
                sealed_shown.append(gene)
            return
        _open(fold.get(gene, "unknown"), f"{gene} (a lane of Figure 1)")

    # every row of the older list whose gene id is of the open half, read by its gene id at its list's release: what
    # IDTrack reads of the two lists is counted on the rows of the open half alone (the joins without a tool count
    # every row, `_page`)
    readings = {r[0]: _path(api, r[0], lists[0]["read_at"], asked) for r in rows[0] if fold.get(r[0]) == "open"}
    kinds = {g: _kind(p, g) for g, p in readings.items()}
    newer_answers = {_base(x) for r in rows[1] if fold.get(r[0]) == "open"
                     for x in _path(api, r[0], lists[1]["read_at"], asked)["answer"]}
    newer_ids = {r[0] for r in rows[1]}
    orphans = [g for g in readings if g not in newer_ids]
    made = {k: sum(kinds[g] == k or (k == "record" and kinds[g] in ("another_id", "version", "same"))
                   for g in orphans) for k in ("record", "inferred", "none")}
    whole = page["whole"]
    whole["read_half"] = {"half": "open", "rows": len(readings), "of": len(rows[0])}
    whole["read_by_id"] = {k: sum(v == k for v in kinds.values()) for k in ("same", "version", "another_id",
                                                                           "inferred", "none", "undecided")}
    meets = {g for g in readings if any(_base(x) in newer_answers for x in readings[g]["answer"])}
    whole["without_partner_read"] = {
        "rows": len(orphans), **made, "to_a_gene": made["record"] + made["inferred"],
        "meet_the_newer_list": sum(g in meets for g in orphans),
        "meet_on_the_record": sum(g in meets and kinds[g] != "inferred" for g in orphans),
        "meet_on_an_inferred_link": sum(g in meets and kinds[g] == "inferred" for g in orphans)}
    # the join itself: each row of the older list without a partner by gene id, read at its list's release and asked
    # at the newer list's
    there = {g: _path(api, g, lists[0]["read_at"], lists[1]["read_at"]) for g in orphans}
    kind_there = {g: _kind(p, g) for g, p in there.items()}
    met = [g for g in orphans if any(_base(x) in newer_ids for x in there[g]["answer"])]
    whole["without_partner_asked_at_the_newer_release"] = {
        "rows": len(orphans), "asked_at": lists[1]["read_at"], "meet": len(met),
        "meet_on_the_record": sum(kind_there[g] != "inferred" for g in met),
        "meet_on_an_inferred_link": sum(kind_there[g] == "inferred" for g in met),
        "to_a_gene_the_newer_list_does_not_hold": sum(kind_there[g] not in ("none", "undecided") for g in orphans)
        - len(met),
        "none": sum(kind_there[g] in ("none", "undecided") for g in orphans)}
    # every row of the older list read at its list's release and asked at the newer list's, judged by the rows' own
    # gene ids: where the newer list holds the row's own id, that id is the right row; where it does not, these two
    # lists hold no truth for the row (not judged)
    asked_newer = {g: (there[g] if g in there else _path(api, g, lists[0]["read_at"], lists[1]["read_at"]))
                   for g in readings}
    own = [g for g in readings if g in newer_ids]
    on_own = [g for g in own if any(_base(x) == g for x in asked_newer[g]["answer"])]
    on_another = [g for g in own if g not in on_own and any(_base(x) in newer_ids for x in asked_newer[g]["answer"])]
    inferred_own = sum(_kind(asked_newer[g], g) == "inferred" for g in on_own)
    whole["read_and_asked_at_the_newer_release"] = {
        "rows": len(readings), "asked_at": lists[1]["read_at"],
        "own_id_in_the_newer_list": len(own), "on_the_own_id": len(on_own), "on_another_row": len(on_another),
        "on_the_own_id_by_an_inferred_link": inferred_own,
        "own_id_and_no_row": len(own) - len(on_own) - len(on_another),
        "not_judged_meet": len(met), "not_judged": len(orphans)}
    whole["read_meets"] = {"rows": len(meets), "on_an_inferred_link": sum(kinds[g] == "inferred" for g in meets),
                           "on_the_record": sum(kinds[g] != "inferred" for g in meets)}

    # the groups of lanes
    line_of = [{r[0]: i + 1 for i, r in enumerate(rs)} for rs in rows]
    name_of = [{r[0]: r[1] for r in rs} for rs in rows]
    ids_named = [{}, {}]
    for k, rs in enumerate(rows):
        for r in rs:
            ids_named[k].setdefault(r[1], []).append(r[0])
    count = {"two_names": (whole["shared_ids_two_names"], "gene ids that the two lists write under two names"),
             "two_genes": (whole["names_on_two_ids"], "names that the two lists write on two gene ids"),
             "by_name": (whole["read_by_id"]["inferred"], "rows of the older list read on an inferred link"),
             "merge": (whole["read_by_id"]["another_id"], "rows of the older list that Ensembl's record carries to "
                                                         "another gene id"),
             "ends": (whole["read_by_id"]["none"], "rows of the older list with no gene to answer with")}
    groups, threads = [], {}
    for key, words, by, followed in FIG1["groups"]:
        reads = []
        for what in followed:
            for k, lst in enumerate(lists):
                if by == "name":
                    genes = [g for g in name_of[k] if name_of[k][g] == what] if not what.startswith("ENSG") \
                        else [what]
                else:
                    genes = [what] if what in name_of[k] else []
                for gene in genes:
                    identifier = name_of[k][gene] if by == "name" else gene
                    path = _path(api, identifier, lst["read_at"], asked)
                    reads.append({"list": k, "line": line_of[k][gene], "gene": gene, "name": name_of[k][gene],
                                  "by": by, **path})
        lanes: list[str] = []
        for read in reads:
            walk = [read["gene"]] + [_base(s["to"]) for s in read["steps"] if s["to"].startswith("ENSG")]
            for gene in walk:
                if gene not in lanes:
                    lanes.append(gene)
        for read in reads:
            open_half(read["gene"])
        for gene in lanes:
            threads[gene] = _thread(api, gene) | {"fold": fold.get(gene, "unknown")}
        groups.append({"kind": key, "words": words, "read_by": by, "lanes": lanes, "reads": reads,
                       "rows_of_kind": count[key][0], "rows_of_kind_are": count[key][1]})

    # the open record: the answer of the instance's row, with its levels and what it rests on
    lead = [r for r in groups[0]["reads"] if r["list"] == 0][0]
    answer = lead["answer"][0]
    gene = _base(answer)
    place = None
    for node in api.convert(gene, from_release=asked, to_release=asked, explain=True).path.nodes:
        for p in getattr(node, "places", ()):
            place = {"region": p.region, "start": p.start, "end": p.end, "strand": p.strand, "assembly": p.assembly}
    levels = []
    for level, words, database in LEVELS:
        found = api.convert(gene, from_release=asked, to_release=asked, final_database=database)
        ids = list(found.targets("best"))
        ensembl = None
        if ids and level != "gene":
            back = _path(api, ids[0], asked, asked)
            prefix = {"transcript": "ENST", "protein": "ENSP"}[level]
            ensembl = next((s["to"] for s in back["steps"] if s["to"].startswith(prefix)), None)
        levels.append({"level": level, "ensembl": answer if level == "gene" else ensembl, "database": words,
                       "ids": ids, "status": found.status})
    record = {"gene": answer, "release": asked, "name": _name(api, answer, asked), "place": place, "levels": levels,
              "asked": lead["asked"], "read_at": lead["read_at"],
              "recorded_steps": sum(s["kind"] == "history" for s in lead["steps"]),
              "undated": list(api.convert(lead["asked"], to_release=asked).targets("best"))}

    description = api.describe()
    dates = api.release_dates()
    years = {str(r): [dates[r].year, dates[r].month] for r in range(SHELF[0], SHELF[1] + 1) if dates.get(r)}
    # the year of the newest release each list's ids date to (the instance's two references), from the same dates
    newest = [dates[lst["high"]].year for lst in lists]
    page["years"] = {"older": newest[0], "newer": newest[1], "apart": newest[1] - newest[0],
                     "of": "the newest release of each list's band by its gene ids (API.release_dates)"}
    assemblies = {str(r): a.name for a in description.assemblies for r in a.serves if SHELF[0] <= r <= SHELF[1]}
    return {"shelf": list(SHELF), "asked": asked, "years": years, "assemblies": assemblies, "page": page,
            "groups": groups, "threads": threads, "record": record, "crossings": [_crossing(api, data, threads)],
            "sealed_shown": sealed_shown,
            "chosen": {"series": FIG1["series"], "gene": FIG1["gene"],
                       "window": f"{FIG1['before']} rows before the gene and {FIG1['after']} after it, in the older "
                                 "list's order",
                       "groups": {key: list(followed) for key, _, _, followed in FIG1["groups"]},
                       "crossing": "the rule of the experiment's report, not a name"},
            "read_from": ["the graph, through IDTrack: API.convert (each id at each release; the paths, with "
                          "explain; final_database for the levels), API.names_of, API.release_dates, API.describe",
                          FOLD.format(organism=organism) + ": fold"]}


def _crossing(api, data: Path, threads: dict[str, Any]) -> dict[str, Any]:
    """An identifier of another database that Ensembl attached to a gene at earlier releases and that no table of
    the release asked holds, read to its gene: the unit the experiment's rule names."""
    spec = FIG1["crossing"]
    organism = spec["organism"]
    derived = data / "experiments" / spec["experiment"] / "derived"
    from idtrack_reproducibility.paper import sources

    label = sources.LABELS[spec["experiment"]]
    census = {r["identifier"]: r for r in _table(derived / "census" / f"{organism}.tsv.gz")
              if r["family"] in spec["families"]}
    units = [r for r in _table(derived / "score" / f"units_{organism}_idtrack-{label}.tsv.gz")
             if r["family"] in spec["families"] and r["fold"] == "open" and r["idtrack_recorded_class"] == "right"
             and spec["last"][0] <= int(r["last_release"]) <= spec["last"][1]]
    most = max(int(census[r["identifier"]]["n_releases"]) for r in units)
    unit = sorted((r for r in units if int(census[r["identifier"]]["n_releases"]) == most),
                  key=lambda r: (-float(r["identity"] or 0), r["identifier"]))[0]
    _open(unit["fold"], unit["identifier"])
    seen = census[unit["identifier"]]
    last = int(seen["last_release"])
    path = _path(api, unit["identifier"], last, SHELF[1])
    gene = _base(path["answer"][0])
    threads[gene] = _thread(api, gene) | {"fold": "the unit's: " + unit["fold"]}
    out = {}
    for words, database in KEYS:
        found = api.convert(unit["identifier"], from_release=last, to_release=SHELF[1], final_database=database)
        out[words] = list(found.targets("best")) if found.status == "converted" else []
    held = sum(1 for r in census.values() if r["at_last_any"] == "False" and r["at_last_other_assembly"] == "False")
    return {"identifier": unit["identifier"], "database": path["steps"][0]["databases"][0], "family": unit["family"],
            "first_release": int(seen["first_release"]), "last_release": last, "n_releases": int(seen["n_releases"]),
            "in_a_table_of_the_release_asked": seen["at_last_any"] == "True", "truth": unit["truth_source"],
            "identity": float(unit["identity"]) if unit["identity"] else None, "fold": unit["fold"],
            "words": spec["words"], "gene": gene, "out": out, **path,
            "identifiers_of_its_kind": held,
            "identifiers_of_its_kind_are": "UniProt accessions that Ensembl attached to a human gene at some "
                                           "release and that no table of the last release holds",
            "read_from": [f"experiments/{spec['experiment']}/derived/census/{organism}.tsv.gz",
                          f"experiments/{spec['experiment']}/derived/score/units_{organism}_idtrack-{label}.tsv.gz",
                          "the graph, through IDTrack: API.convert with explain; final_database for its gene's "
                          "records elsewhere"]}


# ---- Figures 2 and 4 --------------------------------------------------------------------------------------------


def _entry(api, gene: str, release: int) -> dict[str, Any]:
    out: dict[str, Any] = {"gene": gene, "release": release, "ids": {}}
    for words, database in KEYS:
        try:
            ids, _ = api.gene_to_database(gene, database, release)
        except Exception:  # noqa: BLE001  the database is not attached at this release
            ids = []
        out["ids"][words] = list(ids)
    return out


def _route_file(route: str, label: str) -> str:
    return f"genes_{route}_{label}.tsv" if route == "idtrack" else f"genes_{route}.tsv"


def _loci(data: Path, repository: Path = REPOSITORY) -> dict[str, Any]:
    """The loci of Figure 2, read from the recount's truth folder of the pair (`FIG2`); awaited (`sources.Awaited`)
    where the data root does not hold that folder's tables."""
    import pandas as pd

    from idtrack_reproducibility.paper import sources

    spec = LOCI
    root = data / "experiments" / "recount"
    rel_truth = f"experiments/recount/truth/{spec['library']}/{spec['rule']}/{spec['a']}_{spec['b']}"
    truth = data / rel_truth
    label = sources.label("recount", repository)
    files = ["table.parquet", "classes.tsv"] + [_route_file(route, label) for route in ROUTES]
    if not all((truth / f).is_file() for f in files):
        raise sources.Awaited(f"recount: the truth of {spec['library']}, {spec['rule']}, {spec['a']} to "
                              f"{spec['b']} ({rel_truth})")
    tables = {r: {kind: pd.read_parquet(root / "genes" / spec["assembly"] / f"{r}.{kind}.parquet")
                  for kind in ("genes", "exons", "tx")} for r in (spec["a"], spec["b"])}
    pairs = pd.read_parquet(truth / "table.parquet")
    classes = pd.read_csv(truth / "classes.tsv", sep="\t").set_index("a_gene")
    verdicts = {route: pd.read_csv(truth / _route_file(route, label), sep="\t").set_index("a_gene")
                for route in ROUTES}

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
                          *(f"{rel_truth}/{_route_file(route, label)}" for route in ROUTES),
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


def _fig2(api, data: Path) -> dict[str, Any]:
    return {"loci": _loci(data), "chosen": {"genes": {kind: gene for kind, gene in FIG2["genes"]},
                                             "library": FIG2["library"], "releases": [FIG2["a"], FIG2["b"]]}}


def _fig4(api, data: Path) -> dict[str, Any]:
    return {"statements": _statements(api, data), "chosen": {"gene": FIG4["gene"],
                                                              "releases": [FIG4["a"], FIG4["b"]]}}


COLLECTORS = {"fig1": _fig1, "fig2": _fig2, "fig4": _fig4}
"""The figures that hold cases, each with the function that reads them."""


def collect(figure: str, data: Path, graph: Path, api=None) -> dict[str, Any]:
    """Read the cases of a figure from the data root and the graph."""
    import idtrack

    api = api or idtrack.API.load(str(graph))
    description = api.describe()
    out = {"made_with": {"idtrack": idtrack.__version__,
                         "graph": {"file": Path(graph).name, "organism": description.organism,
                                   "releases": [description.releases[0], description.releases[-1]],
                                   "digest": description.content_digest}}}
    out.update(COLLECTORS[figure](api, Path(data)))
    return out


def write(data: Path, graph: Path, figures: tuple[str, ...] | None = None, log=print) -> list[Path]:
    """Read the cases of `figures` (default: every figure that holds cases) and store each in its file. A figure whose
    tables the data root does not hold (`sources.Awaited`) has no file: one stored before is removed, so that its
    illustration says what it awaits instead of drawing cases its tables no longer hold."""
    import idtrack

    from idtrack_reproducibility.paper import sources

    api = idtrack.API.load(str(graph))
    written = []
    for figure in figures or tuple(COLLECTORS):
        try:
            cases = collect(figure, data, graph, api)
        except sources.Awaited as e:
            file(figure).unlink(missing_ok=True)
            log(f"awaiting\t{figure}: {e.what}")
            continue
        with open(file(figure), "w", encoding="utf-8", newline="\n") as fh:
            json.dump(cases, fh, indent=1, sort_keys=True, ensure_ascii=False)
            fh.write("\n")
        written.append(file(figure))
    return written
