"""Part 5.8 of the table of analyses made after the opening: lists, a portal, models and pooled datasets (rows 8.1 to
8.11 of the paper's note), from the published tables and sealed twins of the experiments `uc_lists`, `portal`,
`uc_models`, `integration` and `expression_twice`, the survey's record of the census's instance, and, for the lists
behind the count tables, the deposits' own rows.

Every row reads a stored table as the experiment wrote it, with the experiment's own interval: a bootstrap over the
deposits, the targets, the datasets, the units or the genes, or Wilson's where the experiment gives it. A difference of
two shares is written in points (100 times the difference); a difference of the tutorial's correlations in the
correlation's own scale. The tutorial's t interval over its three seeds is no interval of the table: its two ends are
rows of their own. The pooled datasets (`integration`) have no held-out counterpart: their rows are of the open half.
"""

from __future__ import annotations

import json

from idtrack_reproducibility.paper.after.base import Row
from idtrack_reproducibility.paper.after.common import REPOSITORY, count, data_root, one, points, read_tsv, row, share, slug
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.8"
LISTS = f"results/experiments/uc_lists/derived/scores/{LABEL}/table.tsv"
LISTS_S = f"results/experiments/sealed/uc_lists/derived/scores/{LABEL}/table_sealed.tsv"
LIST_ROWS = "experiments/uc_lists/derived/routes/{content}.truth.tsv.gz"
"""A deposit's rows with the gene id of each row's reference (`truth_id`), relative to the data root."""
PORTAL = f"results/experiments/portal/scored_{LABEL}/removed_ids.tsv"
PORTAL_S = f"results/experiments/sealed/portal/scored_{LABEL}/removed_ids_sealed.tsv"
POLICIES_S = f"results/experiments/sealed/portal/scored_{LABEL}/policies_sealed.tsv"
POOLED_S = f"results/experiments/sealed/uc_lists/derived/scores/{LABEL}/pooled_sealed.tsv"
LIST_ROUTES = (("exact_target", "exact matching to today's table"), ("idtrack_undated", "IDTrack given no release"),
               ("idtrack_selfdated", "IDTrack with the list dated by itself"),
               ("idtrack_given", "IDTrack given the deposit's release"),
               ("table_right", "the annotation file of the deposit's release, each gene carried by Ensembl's gene "
                               "history"),
               ("table_right_tiers", "the annotation file of the deposit's release, each gene carried through both "
                                     "tiers of Ensembl's record"))
"""The routes of the count tables of row 8.9, as `uc_lists` names them."""
LIST_STATED = {("homo_sapiens", r, "right") for r in ("exact_target", "idtrack_undated", "idtrack_selfdated",
                                                      "table_right")} | {
    ("mus_musculus", r, "right") for r in ("exact_target", "idtrack_undated", "idtrack_selfdated", "table_right")} | {
    ("homo_sapiens", "idtrack_selfdated", "wrong")} | {(o, "table_right_tiers", "wrong") for o in ("homo_sapiens",
                                                                                                "mus_musculus")}
"""The cells of row 8.9's deposits that the list of stated numbers gives (`uc_lists.table_*`,
`uc_lists.idtrack_another_human`, `uc_lists.release_file_another_*`), which the row does not give again."""
VENDOR_ROUTES = ("exact_target", "idtrack_undated", "idtrack_selfdated", "table_right_tiers")
"""The routes of row 8.9's vendor's lists."""
PORTAL_ROUTES = (("idtrack_inferred", "IDTrack"), ("sum_recorded_tiers", "Ensembl's record walked through its tiers"),
                 ("portal", "the portal's own rule"))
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


def _json(rel: str) -> dict:
    with open(REPOSITORY / rel, encoding="utf-8") as fh:
        return json.load(fh)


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
    table = [r for r in read_tsv(REPOSITORY / LISTS) + read_tsv(REPOSITORY / LISTS_S)
             if r["fold"] in ("open", "sealed")]
    held = sorted({r["content"] for r in table if r["fold"] == "sealed" and r["input"] == "deposit_order"
                   and r["organism"] == "homo_sapiens"})
    ids = {c: [x["truth_id"] for x in read_tsv(data_root() / LIST_ROWS.format(content=c)) if x["truth_id"]]
           for c in held}
    out = [row(PART, "8.1", "after.uc_lists.held_out_human_lists", "uc_lists", "sealed", "count", distinct_lists(ids),
               "the held-out human deposits read by order (the deposits of uc_lists.table_*): the distinct gene lists "
               "among them, lists equal id for id (rows with a gene id, in order) counted once",
               f"{LISTS_S}; {LIST_ROWS.format(content='<content>')}",
               k=distinct_lists(ids), n=len(held))]
    wrong = {}
    for r in table:
        if r["input"].startswith("deposit") and r["route"] in ("idtrack_selfdated", "idtrack_undated") and int(r["n"]):
            wrong.setdefault((r["content"], r["organism"], r["fold"]), {})[r["route"]] = int(r["wrong"])
    fewer = sum(v["idtrack_selfdated"] < v["idtrack_undated"] for v in wrong.values())
    src = f"{LISTS}; {LISTS_S}"
    out.append(row(PART, "8.1", "after.uc_lists.dated_fewer_another", "uc_lists", "both", "count", fewer,
                   "the deposit lists of both organisms and both halves with judged rows: those in which IDTrack with "
                   "the list dated by itself puts fewer rows on another gene than IDTrack with no release", src,
                   k=fewer, n=len(wrong)))
    for org, word in (("homo_sapiens", "human"), ("mus_musculus", "mouse")):
        for route, rword in (("idtrack_selfdated", "dated"), ("idtrack_undated", "undated")):
            k = sum(v[route] for (c, o, f), v in wrong.items() if o == org)
            out.append(row(PART, "8.1", f"after.uc_lists.another_rows.{word}.{rword}", "uc_lists", "both", "count", k,
                           f"the {word} deposit lists of both halves: rows IDTrack "
                           f"{'with the list dated by itself' if rword == 'dated' else 'with no release'} puts on "
                           "another gene", src, k=k))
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
    rows = [r for r in read_tsv(REPOSITORY / PORTAL) if r["migration"] == "schema_7_0"
            and r["organism"] == "homo_sapiens" and r["fold"] == "open"]
    r = largest_merged(rows)
    pool = sum(1 for x in rows if x["record_class"] == "merged_into_present" and x["census_nnz"].isdigit())
    pop = ("the removed human gene ids of the open half (schema 7.0) that the record merged into a gene still "
           "present, with the census's count: the one with the most non-zero values in the portal's build "
           f"{r['census_build']}")
    return [
        row(PART, "8.2", "after.portal.case_symbol", "portal", "open", "text", r["name"],
            f"{pop}: its symbol (gene id {r['feature_id']})", PORTAL, n=pool),
        row(PART, "8.2", "after.portal.case_merged_into", "portal", "open", "text", r["place_gene_name"],
            f"{pop}: the symbol of the gene the record merged it into (gene id {r['record_successors_target']})",
            PORTAL),
        row(PART, "8.2", "after.portal.case_nonzero", "portal", "open", "count", int(r["census_nnz"]),
            f"{pop}: its non-zero values in that build", PORTAL),
        row(PART, "8.2", "after.portal.case_datasets", "portal", "open", "count", int(r["census_n_datasets"]),
            f"{pop}: the datasets that measure it in that build", PORTAL),
    ]


# --- rows 8.3 and 8.4: the classifier and the tutorial ---------------------------------------------------------------


def models_rows() -> list[Row]:
    """Row 8.3: the classifier's labels by IDTrack less the reference route (the release the deposit states, else
    the release dated), mean over the deposits of both halves; reach: per held-out human model, IDTrack against the
    tables of every release. Row 8.4: the tutorial's output, read less exact, on the conditions whose target exact
    matching pads, per condition, per seed, over seeds and over conditions, and on the conditions whose target both
    arms feed."""
    src = f"{MODELS_S}/classify_pooled_sealed.tsv"
    r = one(read_tsv(REPOSITORY / src), reading="cell", level="lineage", route=IDTRACK, fold="both")
    lo, hi = ci(r["minus_reference_ci"])
    out = [row(PART, "8.3", "after.uc_models.labels_idtrack_minus_reference", "uc_models", "both", "points",
               points(r["minus_reference"]), "the share of cells the classifier labels as their authors did (lineage), "
               "IDTrack less the route under the release the deposit states (else the release its list dates to), in "
               "points, mean over the deposits of both halves", src, n=int(r["deposits"]), low=points(lo),
               high=points(hi), interval="bootstrap over deposits")]
    src = f"{MODELS_S}/portal_paired_sealed.tsv"
    r = one(read_tsv(REPOSITORY / src), organism="homo_sapiens", idtrack=IDTRACK, route="release_latest",
            fold="sealed")
    n = int(r["models"])
    for what, col, words in (("more", "models_ahead", "more"), ("fewer", "models_behind", "fewer"),
                             ("level", "models_level", "as many")):
        out.append(row(PART, "8.3", f"after.uc_models.reach_models_{what}", "uc_models", "sealed", "count",
                       int(r[col]), f"the held-out human models: those of whose absent features IDTrack reaches a "
                       f"name of the portal for {words} than the tables of every release (release_latest)".replace(
                           "as many than", "as many as"),
                       src, k=int(r[col]), n=n))
    tutorial = read_tsv(REPOSITORY / TUTORIAL)
    rows = [x for x in tutorial if x["set"] == "padded_exact" and x["metric"] == "pearson_de_delta"]
    pop = ("the tutorial's test conditions whose target exact matching pads: the correlation of the change of the "
           "most changed genes, the arm whose targets IDTrack reads less the arm exact (a difference of correlations)")
    m = one(rows, seed="mean_of_seeds")
    out.append(row(PART, "8.4", "after.uc_models.tutorial_conditions_lower", "uc_models", "open", "count",
                   int(m["read_lower"]), f"{pop}: the conditions (over the three seeds) where it is lower", TUTORIAL,
                   k=int(m["read_lower"]), n=int(m["conditions"])))
    seeds = sorted((x for x in rows if x["seed"].isdigit()), key=lambda x: int(x["seed"]))
    for x in seeds:
        out.append(row(PART, "8.4", f"after.uc_models.tutorial_difference_seed_{x['seed']}", "uc_models", "open",
                       "points", float(x["difference"]), f"{pop}: seed {x['seed']}, mean over its conditions",
                       TUTORIAL, n=int(x["conditions"])))
    for end, pick in (("lowest", min), ("highest", max)):
        out.append(row(PART, "8.4", f"after.uc_models.tutorial_difference_seed_{end}", "uc_models", "open", "points",
                       pick(float(x["difference"]) for x in seeds), f"{pop}: the {end} of the per-seed differences "
                       "(each the mean over its conditions)", TUTORIAL, n=len(seeds)))
    for set_, stem, words in (("padded_exact", "tutorial_difference_mean_of_seeds", pop),
                              ("fed_both", "tutorial_fed_both_difference",
                               "the tutorial's test conditions whose target both arms feed (set fed_both; not an arm "
                               "fed the same input twice: the arms still differ in the other genes they feed): the "
                               "same difference of correlations")):
        x = one(tutorial, set=set_, metric="pearson_de_delta", seed="mean_of_seeds")
        out.append(row(PART, "8.4", f"after.uc_models.{stem}", "uc_models", "open", "points", float(x["difference"]),
                       f"{words}: the mean of the per-seed differences", TUTORIAL, n=int(x["conditions"])))
        for end, col in (("low", "low"), ("high", "high")):
            out.append(row(PART, "8.4", f"after.uc_models.{stem}_t_{end}", "uc_models", "open", "points",
                           float(x[col]), f"{words}: the {'lower' if end == 'low' else 'upper'} end of the 95 % t "
                           f"interval of that mean ({x['interval']})", TUTORIAL, n=int(x["conditions"])))
    x = one(rows, seed="pooled_conditions")
    out.append(row(PART, "8.4", "after.uc_models.tutorial_difference_pooled_conditions", "uc_models", "open", "points",
                   float(x["difference"]), f"{pop}: the mean over the conditions pooled, with the interval of the "
                   f"experiment's bootstrap over the targets ({x['interval']})", TUTORIAL, n=int(x["conditions"]),
                   low=float(x["low"]), high=float(x["high"]), interval="bootstrap over targets"))
    return out


# --- row 8.5: pooled datasets -----------------------------------------------------------------------------------------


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
            out.append(row(PART, "8.5", f"after.integration.all_twelve.{route}.{what}", "integration", "open", "count",
                           int(a[what]), f"the genes of the twelve datasets of one tissue, joined by {words}: {desc} "
                           "at all twelve", src, k=int(a[what]), n=int(a["truth_shared"]) if what == "lost" else None))
        for what, desc in (("lost", "genes lost"), ("wrong", "keys whose rows join two genes")):
            p = s["pairs"][route][what]
            out.append(row(PART, "8.5", f"after.integration.pairs.{route}.{what}", "integration", "open", "count",
                           float(p["mean"]), f"every pair of the twelve datasets, joined by {words}: {desc}, mean "
                           "over the pairs", src, n=int(p["pairs"]), low=float(p["lo"]), high=float(p["hi"]),
                           interval="bootstrap over datasets"))
    src = f"{INTEGRATION}/downstream_summary.json"
    d = _json(src)["harmonizer_minus_name"]
    out.append(row(PART, "8.5", "after.integration.classifier_harmonizer_minus_name", "integration", "open",
                   "points", points(d["mean"]), "the share of a held-out dataset's cells a classifier trained on the "
                   "others labels right, on the harmonizer's feature space less on the join by name's, in points, mean "
                   "over the held-out datasets", src, n=int(d["n"]), low=points(d["lo"]), high=points(d["hi"]),
                   interval="bootstrap over datasets"))
    return out


# --- row 8.8: what is among the genes a pooling loses ------------------------------------------------------------------


def among_rows() -> list[Row]:
    """Row 8.8: the same twelve datasets at all twelve, per route: the named protein-coding genes of the truth's
    shared space lost; of the variable genes of that space, those lost and those joined to another gene; the share of
    the datasets' molecules on rightly joined keys, the mean over the datasets."""
    src = f"{INTEGRATION}/summary.json"
    s = _json(src)
    out = []
    for route, words in INTEGRATION_ROUTES:
        if route == "release_aware":
            continue
        a, among = s["at_all"][route], s["among_lost"][route]
        stem = f"after.integration.all_twelve.{route}"
        said = f"the genes of the twelve datasets of one tissue, joined by {words}"
        out.append(count(PART, "8.8", f"{stem}.lost_pc", "integration", "open", int(a["lost_pc"]),
                         int(a["truth_shared_pc"]), f"{said}: named protein-coding genes of the truth's shared space "
                         "lost at all twelve", src))
        for what, desc in (("lost_hvg", "lost"), ("wrong_hvg", "joined to another gene")):
            out.append(count(PART, "8.8", f"{stem}.{what}", "integration", "open", int(among[what]),
                             int(among["hvg_in_truth_space"]), f"{said}: of the variable genes of the truth's shared "
                             f"space, those {desc} at all twelve", src))
        out.append(row(PART, "8.8", f"{stem}.molecules_right", "integration", "open", "share",
                       float(a["mol_right_mean"]), f"{said}: the share of a dataset's molecules on rightly joined "
                       "keys, the mean over the datasets", src, n=int(a["k"])))
    return out


# --- row 8.6: the instance chosen by the census's rule ----------------------------------------------------------------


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
        out.append(row(PART, "8.6", f"after.uc_lists.instance_same_gene_{tag}.{slug(SERIES)}", "uc_lists", "both",
                       "count", k, f"the series the census's rule picks ({SERIES}): of the largest differences between "
                       f"its two samples {words}, those that are one gene under two names", src, k=k, n=n))
    return out


# --- row 8.7: expression measured twice -------------------------------------------------------------------------------


def twice_rows() -> list[Row]:
    """Row 8.7: the held-out genes of the datasets in which one tissue's expression was measured on two platforms
    keyed by different identifiers, per route: the share joined to the right partner (of the genes with a partner);
    the paired difference IDTrack less the recipe."""
    src = f"{TWICE}/rates_sealed.tsv"
    rows = read_tsv(REPOSITORY / src)
    pub = f"results/experiments/expression_twice/score/idtrack-{LABEL}/rates.tsv"
    rows += [r for r in read_tsv(REPOSITORY / pub) if r["fold"] == "sealed"]
    out = []
    for route, words in TWICE_ROUTES:
        r = one(rows, route=route, fold="sealed", stratum="all", decile="all")
        interval = "wilson" if int(r["judged_units"]) == int(r["genes"]) else "bootstrap over units"
        out.append(row(PART, "8.7", f"after.expression_twice.right.{route}", "expression_twice", "sealed", "share",
                       float(r["right_share"]), f"the held-out genes measured on both platforms that have a partner: "
                       f"the share {words} joins to the right partner", src if route in ("recipe", "idtrack") else pub,
                       k=int(r["right"]), n=int(r["decided"]), low=float(r["right_lo"]), high=float(r["right_hi"]),
                       interval=interval))
    src = f"{TWICE}/paired_sealed.tsv"
    r = one(read_tsv(REPOSITORY / src), fold="sealed", route="idtrack", against="recipe", stratum="all",
            measure="right")
    out.append(row(PART, "8.7", "after.expression_twice.idtrack_minus_recipe", "expression_twice", "sealed", "points",
                   points(r["difference"]), "the held-out genes with a partner that both decide: the share joined "
                   "right by IDTrack less by the recipe, in points", src, n=int(r["genes"]), low=points(r["lo"]),
                   high=points(r["hi"]), interval="bootstrap over genes"))
    return out


# --- row 8.9: the count tables, route by route ------------------------------------------------------------------------


def tables_rows() -> list[Row]:
    """Row 8.9: the held-out deposits read by order (input `deposit_order`, the population of `uc_lists.table_*`),
    per organism and route, the share of the rows read right and the rows put on another gene, where the list of
    stated numbers does not give them (`LIST_STATED`); and the vendor's own lists read with their gene ids hidden
    (input `vendor_whole`, both halves: the vendor's lists have no held-out row), per organism and route."""
    pooled = read_tsv(REPOSITORY / POOLED_S)
    out = []
    for org, word in (("homo_sapiens", "human"), ("mus_musculus", "mouse")):
        for route, words in LIST_ROUTES:
            r = one(pooled, input="deposit_order", organism=org, fold="sealed", route=route)
            pop = f"the rows of the held-out {word} deposits read by order (their names alone), read by {words}"
            for what in ("right", "wrong"):
                if (org, route, what) not in LIST_STATED:
                    out.append(_table_cell(r, f"after.uc_lists.rows.{word}.{route}.{what}", "sealed", what, pop,
                                           "deposits"))
        for route in VENDOR_ROUTES:
            words = dict(LIST_ROUTES)[route]
            r = one(pooled, input="vendor_whole", organism=org, fold="both", route=route)
            pop = (f"the rows of the vendor's own {word} reference lists, both halves, their gene ids hidden and their "
                   f"names read by {words}")
            for what in ("right", "wrong"):
                out.append(_table_cell(r, f"after.uc_lists.vendor.{word}.{route}.{what}", "both", what, pop, "lists"))
    return out


def _table_cell(r: dict, name: str, half: str, what: str, pop: str, units: str) -> Row:
    """A cell of row 8.9: the rows read right, as a share with the experiment's own interval (its bootstrap over
    `units` where the cell holds several, Wilson's over rows where it holds one), or the rows put on another gene, a
    count."""
    k, n = int(r[what]), int(r["n"])
    if what == "wrong":
        return count(PART, "8.9", name, "uc_lists", half, k, n, f"{pop}: the rows put on another gene", POOLED_S)
    interval = {"bootstrap_series": f"bootstrap over {units}", "wilson_rows": "wilson"}[r["interval"]]
    return row(PART, "8.9", name, "uc_lists", half, "share", share(k, n), f"{pop}: the share of the rows given their "
               "own gene id", POOLED_S, k=k, n=n, low=float(r["lo"]), high=float(r["hi"]), interval=interval)


# --- row 8.10: pooled datasets, per pair ------------------------------------------------------------------------------


def pairs_rows() -> list[Row]:
    """Row 8.10: every pair of the twelve datasets, joined by name and by IDTrack reading the names alone: the named
    protein-coding genes lost and the keys among them whose rows join two genes, mean over the pairs with the interval
    over datasets; and the paired differences of the two routes (IDTrack reading the names alone less the join by
    name), as the experiment's summary gives them."""
    src = f"{INTEGRATION}/summary.json"
    s = _json(src)
    words = dict(INTEGRATION_ROUTES)
    out = []
    for route in ("name", "idtrack_names"):
        for what, desc in (("lost_pc", "named protein-coding genes lost"),
                           ("wrong_pc", "keys of named protein-coding genes whose rows join two genes")):
            p = s["pairs"][route][what]
            out.append(row(PART, "8.10", f"after.integration.pairs.{route}.{what}", "integration", "open", "count",
                           float(p["mean"]), f"every pair of the twelve datasets, joined by {words[route]}: {desc}, "
                           "mean over the pairs", src, n=int(p["pairs"]), low=float(p["lo"]), high=float(p["hi"]),
                           interval="bootstrap over datasets"))
    for what, desc in (("lost", "genes lost"), ("wrong", "keys whose rows join two genes"),
                       ("lost_pc", "named protein-coding genes lost"),
                       ("wrong_pc", "keys of named protein-coding genes whose rows join two genes")):
        p = s["paired"]["idtrack_names_minus_name"][what]
        out.append(row(PART, "8.10", f"after.integration.paired.idtrack_names_minus_name.{what}", "integration",
                       "open", "count", float(p["mean"]), f"every pair of the twelve datasets: {desc} by IDTrack "
                       "reading the names alone less by the join by name, paired, mean over the pairs", src,
                       n=int(p["pairs"]), low=float(p["lo"]), high=float(p["hi"]), interval="bootstrap over datasets"))
    return out


# --- row 8.11: the portal over both halves and in mouse ---------------------------------------------------------------


def portal_more_rows() -> list[Row]:
    """Row 8.11: the portal's change of pinned release (schema 7.0): of the removed human ids of both halves and of
    the removed mouse ids of the sealed half, those each route restores (right by place), and the portal's own rule's
    answers; and the non-zero values the removed human ids held in the portal's build before the change (both halves:
    the published file and its sealed twin), all of them and those under ids that Ensembl's record merged into a gene
    still present."""
    policies = read_tsv(REPOSITORY / POLICIES_S)
    out = []
    for org, half, word in (("homo_sapiens", "both", "human"), ("mus_musculus", "sealed", "mouse")):
        for route, words in PORTAL_ROUTES:
            r = one(policies, migration="schema_7_0", organism=org, region="primary", half=half, policy=route)
            n = int(r["ids"])
            pop = (f"the removed {word} gene ids of the portal's change of pinned release (schema 7.0), "
                   f"{'both halves' if half == 'both' else 'the sealed half'}")
            out.append(count(PART, "8.11", f"after.portal.{word}_{half}.{route}.right", "portal", half,
                             int(r["right_by_place"]), n, f"{pop}: those {words} answers with the gene at the id's "
                             "place", POLICIES_S))
            if route == "portal":
                out.append(count(PART, "8.11", f"after.portal.{word}_{half}.{route}.answered", "portal", half,
                                 int(r["answered"]), n, f"{pop}: those {words} answers with a gene", POLICIES_S))
    rows = [r for r in read_tsv(REPOSITORY / PORTAL) + read_tsv(REPOSITORY / PORTAL_S)
            if r["migration"] == "schema_7_0" and r["organism"] == "homo_sapiens"]
    if len({r["feature_id"] for r in rows}) != len(rows):
        raise ValueError("a removed id twice in the portal's two files")
    counted = [r for r in rows if r["census_nnz"].isdigit()]
    builds = {r["census_build"] for r in counted}
    pop = (f"the removed human gene ids of the portal's change of pinned release (schema 7.0), both halves, with a "
           f"count of the portal's build {', '.join(sorted(builds))}")
    for name, pick, words in (("all", lambda r: True, "every such id"),
                              ("merged_into_present", lambda r: r["record_class"] == "merged_into_present",
                               "those Ensembl's record merged into a gene still present")):
        have = [r for r in counted if pick(r)]
        out.append(row(PART, "8.11", f"after.portal.removed_nonzero.{name}", "portal", "both", "count",
                       sum(int(r["census_nnz"]) for r in have), f"{pop}: the non-zero values they held in that build, "
                       f"{words}", f"{PORTAL}; {PORTAL_S}", n=len(have)))
    return out


def rows() -> list[Row]:
    """Every row of part 5.8, in the order of the note."""
    out = (lists_rows() + portal_rows() + models_rows() + integration_rows() + instance_rows() + twice_rows()
           + among_rows() + tables_rows() + pairs_rows() + portal_more_rows())
    return sorted(out, key=lambda r: tuple(int(x) for x in r.row.split(".")))
