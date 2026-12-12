"""Part 5.8 of the table of analyses made after the opening: lists, a portal, models and pooled datasets (rows 8.1 to
8.7 of the paper's note), from the published tables and sealed twins of the experiments `uc_lists`, `portal`,
`uc_models`, `integration` and `expression_twice`, the survey's record of the census's instance, and, for the lists
behind the count tables, the deposits' own rows.

Every row reads a stored table as the experiment wrote it, with the experiment's own interval: a bootstrap over the
deposits, the models, the datasets or the genes, or Wilson's where the experiment gives it. The pooled datasets
(`integration`) have no held-out counterpart: their rows are of the open half.
"""

from __future__ import annotations

import csv
import gzip
import json
from pathlib import Path

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.paper.after.base import Row

REPOSITORY = Path(__file__).resolve().parents[4]
LABEL = "0.2.0"
PART = "5.8"
LISTS = f"results/experiments/uc_lists/derived/scores/{LABEL}/table.tsv"
LISTS_S = f"results/experiments/sealed/uc_lists/derived/scores/{LABEL}/table_sealed.tsv"
LIST_ROWS = "experiments/uc_lists/derived/routes/{content}.truth.tsv.gz"
"""A deposit's rows with the gene id of each row's reference (`truth_id`), relative to the data root."""
PORTAL = f"results/experiments/portal/scored_{LABEL}/removed_ids.tsv"
MODELS_S = f"results/experiments/sealed/uc_models/derived/tables/{LABEL}"
TUTORIAL = f"results/experiments/uc_models/derived/tables/{LABEL}/finetune_endpoint.tsv"
INTEGRATION = f"results/experiments/integration/scored_{LABEL}"
INSTANCE = "results/experiments/survey/records/census/instance_{series}.json"
SERIES = "GSE243981"
"""The series the census's rule picks (`survey/records/census/instance.json`)."""
TWICE = f"results/experiments/sealed/expression_twice/score/idtrack-{LABEL}"
IDTRACK = "idtrack_inferred:given"
"""IDTrack's reading of the stated keys of `uc_models` (inferred links, the release given)."""
INTEGRATION_ROUTES = (("name", "a join by name"), ("id", "a join by gene id"),
                      ("release_aware", "Ensembl's record walked"), ("idtrack", "IDTrack's harmonizer"),
                      ("idtrack_names", "IDTrack reading the names alone"))
TWICE_ROUTES = (("sym", "a join by symbol"), ("id", "a join by gene id"),
                ("recipe", "the recipe of the sources in turn"),
                ("walk_tiers", "Ensembl's record walked through its tiers"), ("idtrack", "IDTrack"))


def _read(path: Path) -> list[dict]:
    with (gzip.open(path, "rt", encoding="utf-8", newline="") if path.suffix == ".gz" else
          open(path, encoding="utf-8", newline="")) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _repo(rel: str) -> list[dict]:
    return _read(REPOSITORY / rel)


def _json(rel: str) -> dict:
    with open(REPOSITORY / rel, encoding="utf-8") as fh:
        return json.load(fh)


def _num(x) -> str:
    if isinstance(x, int):
        return str(x)
    return f"{float(x):.6f}".rstrip("0").rstrip(".")


def _row(row, name, experiment, half, unit, value, k="", n="", low="", high="", interval="", definition="",
         source="") -> Row:
    end = lambda x: "" if x in ("", None) else _num(x)  # noqa: E731
    return Row(PART, row, name, experiment, half, unit, value if isinstance(value, str) else _num(value), end(k),
               end(n), end(low), end(high), interval, definition, source)


def one(rows: list[dict], **where) -> dict:
    hit = [r for r in rows if all(r[c] == v for c, v in where.items())]
    if len(hit) != 1:
        raise ValueError(f"{len(hit)} rows for {where}")
    return hit[0]


def ci(text: str) -> tuple[float, float]:
    """The ends of an interval written `(low, high)`."""
    lo, hi = text.strip("()").split(",")
    return float(lo), float(hi)


def distinct_lists(lists: dict[str, list[str]]) -> int:
    """The number of distinct lists among `lists` (per deposit, its rows' gene ids in order, rows without one left
    out): lists equal id for id count once."""
    return len({tuple(v) for v in lists.values()})


# --- row 8.1: the lists behind the count tables ----------------------------------------------------------------------


def lists_rows() -> list[Row]:
    """Row 8.1: the held-out human deposits read by order (the population of `uc_lists.table_*`) and the distinct
    gene lists among them; per deposit list of both organisms and both halves, rows on another gene by IDTrack with
    the list dated by itself and with no release, and the lists in which the dated reading has fewer."""
    table = [r for r in _repo(LISTS) + _repo(LISTS_S) if r["fold"] in ("open", "sealed")]
    held = sorted({r["content"] for r in table if r["fold"] == "sealed" and r["input"] == "deposit_order"
                   and r["organism"] == "homo_sapiens"})
    root = Path(CFG.get().experiments).parent
    ids = {c: [x["truth_id"] for x in _read(root / LIST_ROWS.format(content=c)) if x["truth_id"]] for c in held}
    out = [_row("8.1", "after.uc_lists.held_out_human_lists", "uc_lists", "sealed", "count", distinct_lists(ids),
                distinct_lists(ids), len(held),
                definition="the held-out human deposits read by order (the deposits of uc_lists.table_*): the "
                           "distinct gene lists among them, lists equal id for id (rows with a gene id, in order) "
                           "counted once", source=f"{LISTS_S}; {LIST_ROWS.format(content='<content>')}")]
    wrong = {}
    for r in table:
        if r["input"].startswith("deposit") and r["route"] in ("idtrack_selfdated", "idtrack_undated") and int(r["n"]):
            wrong.setdefault((r["content"], r["organism"], r["fold"]), {})[r["route"]] = int(r["wrong"])
    fewer = sum(v["idtrack_selfdated"] < v["idtrack_undated"] for v in wrong.values())
    src = f"{LISTS}; {LISTS_S}"
    out.append(_row("8.1", "after.uc_lists.dated_fewer_another", "uc_lists", "both", "count", fewer, fewer, len(wrong),
                    definition="the deposit lists of both organisms and both halves with judged rows: those in which "
                               "IDTrack with the list dated by itself puts fewer rows on another gene than IDTrack "
                               "with no release", source=src))
    for org, word in (("homo_sapiens", "human"), ("mus_musculus", "mouse")):
        for route, rword in (("idtrack_selfdated", "dated"), ("idtrack_undated", "undated")):
            k = sum(v[route] for (c, o, f), v in wrong.items() if o == org)
            out.append(_row("8.1", f"after.uc_lists.another_rows.{word}.{rword}", "uc_lists", "both", "count", k, k,
                            definition=f"the {word} deposit lists of both halves: rows IDTrack "
                                       f"{'with the list dated by itself' if rword == 'dated' else 'with no release'} "
                                       "puts on another gene", source=src))
    return out


# --- row 8.2: a named case of the portal's loss -----------------------------------------------------------------------


def largest_merged(rows: list[dict]) -> dict:
    """Among removed ids the record merged into a gene still present, with a count of non-zero values in the portal's
    build before the change, the one with the most."""
    have = [r for r in rows if r["record_class"] == "merged_into_present" and r["census_nnz"].isdigit()]
    return max(have, key=lambda r: int(r["census_nnz"]))


def portal_rows() -> list[Row]:
    """Row 8.2: for the portal's change of pinned release the stated numbers read (human, schema 7.0), among the
    removed ids of the open half that the record merged into a gene still present, the one with the most non-zero
    values in the portal's build before the change: its symbol, the gene it was merged into, the values, the
    datasets."""
    rows = [r for r in _repo(PORTAL) if r["migration"] == "schema_7_0" and r["organism"] == "homo_sapiens"
            and r["fold"] == "open"]
    r = largest_merged(rows)
    pool = sum(1 for x in rows if x["record_class"] == "merged_into_present" and x["census_nnz"].isdigit())
    pop = ("the removed human gene ids of the open half (schema 7.0) that the record merged into a gene still "
           "present, with the census's count: the one with the most non-zero values in the portal's build "
           f"{r['census_build']}")
    return [
        _row("8.2", "after.portal.case_symbol", "portal", "open", "text", r["name"], n=pool,
             definition=f"{pop}: its symbol (gene id {r['feature_id']})", source=PORTAL),
        _row("8.2", "after.portal.case_merged_into", "portal", "open", "text", r["place_gene_name"],
             definition=f"{pop}: the symbol of the gene the record merged it into (gene id "
                        f"{r['record_successors_target']})", source=PORTAL),
        _row("8.2", "after.portal.case_nonzero", "portal", "open", "count", int(r["census_nnz"]),
             definition=f"{pop}: its non-zero values in that build", source=PORTAL),
        _row("8.2", "after.portal.case_datasets", "portal", "open", "count", int(r["census_n_datasets"]),
             definition=f"{pop}: the datasets that measure it in that build", source=PORTAL),
    ]


# --- rows 8.3 and 8.4: the classifier and the tutorial ---------------------------------------------------------------


def models_rows() -> list[Row]:
    """Row 8.3: the classifier's labels by IDTrack less the reference route (the release the deposit states, else
    the release dated), mean over the deposits of both halves; reach: per held-out human model, IDTrack against the
    tables of every release. Row 8.4: the tutorial's output, read less exact, on the conditions whose target exact
    matching pads, per condition, per seed, over seeds and over conditions, and on the conditions whose target both
    arms feed."""
    src = f"{MODELS_S}/classify_pooled_sealed.tsv"
    r = one(_repo(src), reading="cell", level="lineage", route=IDTRACK, fold="both")
    lo, hi = ci(r["minus_reference_ci"])
    out = [_row("8.3", "after.uc_models.labels_idtrack_minus_reference", "uc_models", "both", "share",
                float(r["minus_reference"]), n=int(r["deposits"]), low=lo, high=hi, interval="bootstrap over deposits",
                definition="the share of cells the classifier labels as their authors did (lineage), IDTrack less the "
                           "route under the release the deposit states (else the release its list dates to), mean "
                           "over the deposits of both halves", source=src)]
    src = f"{MODELS_S}/portal_paired_sealed.tsv"
    r = one(_repo(src), organism="homo_sapiens", idtrack=IDTRACK, route="release_latest", fold="sealed")
    n = int(r["models"])
    for what, col, words in (("more", "models_ahead", "more"), ("fewer", "models_behind", "fewer"),
                             ("level", "models_level", "as many")):
        out.append(_row("8.3", f"after.uc_models.reach_models_{what}", "uc_models", "sealed", "count", int(r[col]),
                        int(r[col]), n, definition=f"the held-out human models: those of whose absent features IDTrack "
                                                   f"reaches a name of the portal for {words} than the tables of every "
                                                   "release (release_latest)".replace("as many than", "as many as"),
                        source=src))
    rows = [x for x in _repo(TUTORIAL) if x["set"] == "padded_exact" and x["metric"] == "pearson_de_delta"]
    pop = ("the tutorial's test conditions whose target exact matching pads: the correlation of the change of the "
           "most changed genes, the arm whose targets IDTrack reads less the arm exact")
    m = one(rows, seed="mean_of_seeds")
    out.append(_row("8.4", "after.uc_models.tutorial_conditions_lower", "uc_models", "open", "count",
                    int(m["read_lower"]), int(m["read_lower"]), int(m["conditions"]),
                    definition=f"{pop}: the conditions (over the three seeds) where it is lower", source=TUTORIAL))
    for x in sorted((x for x in rows if x["seed"].isdigit()), key=lambda x: int(x["seed"])):
        out.append(_row("8.4", f"after.uc_models.tutorial_difference_seed_{x['seed']}", "uc_models", "open", "number",
                        float(x["difference"]), n=int(x["conditions"]),
                        definition=f"{pop}: seed {x['seed']}, mean over its conditions", source=TUTORIAL))
    seeds = [float(x["difference"]) for x in rows if x["seed"].isdigit()]
    out.append(_row("8.4", "after.uc_models.tutorial_difference_seed_range", "uc_models", "open", "range",
                    f"{_num(min(seeds))} to {_num(max(seeds))}", n=len(seeds), low=min(seeds), high=max(seeds),
                    interval="range over the seeds",
                    definition=f"{pop}: the range of the per-seed differences (each the mean over its conditions), "
                               "lowest to highest", source=TUTORIAL))
    for seed, tag, words in (("mean_of_seeds", "mean_of_seeds_t_interval", "mean of the seeds, with the t interval "
                                                                           "over the three seeds (not a range)"),
                             ("pooled_conditions", "pooled_conditions", "over the conditions pooled, with the "
                                                                        "interval of draws of the targets")):
        x = one(rows, seed=seed)
        out.append(_row("8.4", f"after.uc_models.tutorial_difference_{tag}", "uc_models", "open", "number",
                        float(x["difference"]), n=int(x["conditions"]), low=x["low"], high=x["high"],
                        interval=x["interval"], definition=f"{pop}: {words}", source=TUTORIAL))
    x = one(_repo(TUTORIAL), set="fed_both", metric="pearson_de_delta", seed="mean_of_seeds")
    out.append(_row("8.4", "after.uc_models.tutorial_fed_both_difference", "uc_models", "open", "number",
                    float(x["difference"]), n=int(x["conditions"]), low=x["low"], high=x["high"],
                    interval=x["interval"],
                    definition="the tutorial's test conditions whose target both arms feed (set fed_both; not an "
                               "arm fed the same input twice: the arms still differ in the other genes they feed): "
                               "the same difference, mean of the seeds, with the t interval over the seeds",
                    source=TUTORIAL))
    return out


# --- row 8.5: pooled datasets ------------------------------------------------------------------------------------------


def integration_rows() -> list[Row]:
    """Row 8.5: twelve datasets of one tissue, per route: genes of the truth's shared space lost and keys whose rows
    join two genes, at all twelve and per pair of datasets (mean with the interval over pairs); the classifier's
    accuracy on the harmonizer's space less the join by name's."""
    src = f"{INTEGRATION}/summary.json"
    s = _json(src)
    out = []
    for route, words in INTEGRATION_ROUTES:
        a = s["at_all"][route]
        for what, desc in (("lost", "genes of the truth's shared space lost"),
                           ("wrong", "keys whose rows join two genes")):
            out.append(_row("8.5", f"after.integration.all_twelve.{route}.{what}", "integration", "open", "count",
                            int(a[what]), int(a[what]), int(a["truth_shared"]) if what == "lost" else "",
                            definition=f"the genes of the twelve datasets of one tissue, joined by {words}: {desc} at "
                                       "all twelve", source=src))
        for what, desc in (("lost", "genes lost"), ("wrong", "keys whose rows join two genes")):
            p = s["pairs"][route][what]
            out.append(_row("8.5", f"after.integration.pairs.{route}.{what}", "integration", "open", "number",
                            float(p["mean"]), n=int(p["pairs"]), low=p["lo"], high=p["hi"],
                            interval="bootstrap over datasets",
                            definition=f"every pair of the twelve datasets, joined by {words}: {desc}, mean over the "
                                       "pairs", source=src))
    src = f"{INTEGRATION}/downstream_summary.json"
    d = _json(src)["harmonizer_minus_name"]
    out.append(_row("8.5", "after.integration.classifier_harmonizer_minus_name", "integration", "open", "share",
                    float(d["mean"]), n=int(d["n"]), low=d["lo"], high=d["hi"], interval="bootstrap over datasets",
                    definition="the share of a held-out dataset's cells a classifier trained on the others labels "
                               "right, on the harmonizer's feature space less on the join by name's, mean over the "
                               "held-out datasets", source=src))
    return out


# --- row 8.6: the instance chosen by the census's rule -----------------------------------------------------------------


def instance_rows() -> list[Row]:
    """Row 8.6: for the series the census's rule picks, of the largest differences between its two samples, those
    that are one gene under two names, by fold and by molecules per million."""
    src = INSTANCE.format(series=SERIES)
    m = _json(src)["measures"]
    out = []
    for measure, tag, words in (("log2_ratio", "fold", "by fold"),
                                ("per_million_difference", "per_million", "by molecules per million")):
        x = m[measure]
        k, n = int(x["one_gene_two_names"]), len(x["top"])
        out.append(_row("8.6", f"after.uc_lists.instance_same_gene_{tag}.{SERIES}", "uc_lists", "both", "count", k, k,
                        n, definition=f"the series the census's rule picks ({SERIES}): of the largest differences "
                                      f"between its two samples {words}, those that are one gene under two names",
                        source=src))
    return out


# --- row 8.7: expression measured twice --------------------------------------------------------------------------------


def twice_rows() -> list[Row]:
    """Row 8.7: the held-out genes of the datasets in which one tissue's expression was measured on two platforms
    keyed by different identifiers, per route: the share joined to the right partner (of the genes with a partner);
    the paired difference IDTrack less the recipe."""
    src = f"{TWICE}/rates_sealed.tsv"
    rows = _repo(src)
    pub = f"results/experiments/expression_twice/score/idtrack-{LABEL}/rates.tsv"
    rows += [r for r in _repo(pub) if r["fold"] == "sealed"]
    out = []
    for route, words in TWICE_ROUTES:
        r = one(rows, route=route, fold="sealed", stratum="all", decile="all")
        out.append(_row("8.7", f"after.expression_twice.right.{route}", "expression_twice", "sealed", "share",
                        float(r["right_share"]), int(r["right"]), int(r["decided"]), r["right_lo"], r["right_hi"],
                        "bootstrap over units (Wilson where every unit is one row)",
                        f"the held-out genes measured on both platforms that have a partner: the share {words} joins "
                        "to the right partner", src if route in ("recipe", "idtrack") else pub))
    src = f"{TWICE}/paired_sealed.tsv"
    r = one(_repo(src), fold="sealed", route="idtrack", against="recipe", stratum="all", measure="right")
    out.append(_row("8.7", "after.expression_twice.idtrack_minus_recipe", "expression_twice", "sealed", "share",
                    float(r["difference"]), n=int(r["genes"]), low=r["lo"], high=r["hi"],
                    interval="bootstrap over genes",
                    definition="the same genes: the share joined right by IDTrack less by the recipe", source=src))
    return out


def rows() -> list[Row]:
    """Every row of part 5.8, in the order of the note."""
    out = lists_rows() + portal_rows() + models_rows() + integration_rows() + instance_rows() + twice_rows()
    return sorted(out, key=lambda r: tuple(int(x) for x in r.row.split(".")))
