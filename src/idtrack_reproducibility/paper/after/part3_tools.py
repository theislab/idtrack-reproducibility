"""Part 5.3 of the table of analyses made after the opening: retired gene ids beside Ensembl's service (experiment
`tools`).

The lines are the experiment's kept lines of task a (an old human gene id to its gene at G's release) on the sealed
half (the lineages seen before the freeze left out), as each route's stored outcomes give them
(`runs/<route>/homo_sapiens/outcomes.parquet`). The routes: IDTrack on recorded links and IDTrack's default call (with
inferred links), Ensembl's service followed to its end, the service asked once, and the plain walk of the gene record.

- 3.1: on the lines whose gene record names a successor, the lines right per route and IDTrack less the service
  followed, paired, with the experiment's bootstrap over lineages (`tools.score._paired_half`);
- 3.2: on the other lines, the lines each route answers with nothing; IDTrack's answers there by the tier of the record
  that gives them and by the truth's verdict;
- 3.3: on the lines whose truth decides between genes (right, or wrong in any way), the share right per route with the
  experiment's bootstrap over lineages (`tools.score.boot`);
- 3.4: the default call over every line: its share right, its lines on another gene, its answers where the gene
  record names no successor beyond what the record's gene tier gives, by the class its stored answer carries, and its
  answers where IDTrack on recorded links gives none;
- 3.5: the shares of family A1's lines weighted to the population A1 was drawn from (each cell of A1's allocation by
  its population over the lines it holds), with a bootstrap over lineages within cells.
"""

from __future__ import annotations

import collections
import json

from idtrack_reproducibility.paper.after.common import data_root, points, row, share

PART = "5.3"
EXPERIMENT = "tools"
ORGANISM = "homo_sapiens"
REPS = 1000
"""Draws of every bootstrap: the experiment's own (`tools.score`, `--bootstrap 1000`)."""
SEED = 20261130
"""The experiment's seed of every bootstrap (`tools.score.boot`, `tools.score.paired`)."""
SUCCESSOR, NONE = "has a successor", "no successor"
ROUTES = {"idtrack": "idtrack_{label}_recorded", "default": "idtrack_{label}_inferred", "followed": "rest_followed",
          "once": "rest_one", "walk": "walk"}
WORDS = {"idtrack": "IDTrack on recorded links", "default": "IDTrack's default call", "followed": "the service "
         "followed to its end", "once": "the service asked once", "walk": "the plain walk of the gene record"}
CLASSES = {"content": "transcript_record", "place": "same_coordinates", "shared_identifier": "shared_identifier",
           "tie": "tie"}
"""The class an answer's stored record carries (`answer_class`, its first word) by the name of the note it stands for;
a tie keeps no note of what it rests on. Any other class is counted as `other`."""
A1_MANIFEST = "families/g/queries/homo_sapiens/g_a1_v1.manifest.json"


def _route(word):
    from idtrack_reproducibility.paper.sources import LABEL

    return ROUTES[word].format(label=LABEL)


def _source(words):
    return "; ".join(f"experiments/tools/runs/{_route(w)}/{ORGANISM}/outcomes.parquet" for w in words)


def outcomes():
    """{route word: the sealed half's kept lines of task a, by qid}."""
    import pandas as pd

    from idtrack_reproducibility.experiments import sealed_twin as ST

    out = {}
    for w in ROUTES:
        o = pd.read_parquet(data_root() / "experiments" / "tools" / "runs" / _route(w) / ORGANISM / "outcomes.parquet")
        o = o[(o["task"] == "a") & o["kept"]]
        sealed = {h: d for h, d, _ in ST.frame_halves(o, EXPERIMENT, "unit", "fold")}["sealed"]
        out[w] = sealed.set_index("qid")
    qids = set(out["followed"].index)
    if any(set(o.index) != qids for o in out.values()):
        raise ValueError("the routes' kept lines of the sealed half differ")
    return out


def _paired(o, word, reference, qids):
    """(difference of the shares right, low, high) of route `word` less route `reference` on `qids`, by the
    experiment's paired bootstrap over lineages."""
    import pandas as pd

    from idtrack_reproducibility.experiments.tools import score as TS

    k = pd.concat([o[w].loc[sorted(qids)].reset_index()[["qid", "unit", "kind"]].assign(route=w) for w in
                   (word, reference)]).assign(organism=ORGANISM, subset="all", block="all")
    r = TS._paired_half(k, reference, REPS, SEED, "sealed", collections.defaultdict(int))[0]
    return r["right_minus_ref"], r["right_low"], r["right_high"]


def successor(o) -> list:
    """Row 3.1."""
    qids = set(o["followed"].index[o["followed"]["successor"] == SUCCESSOR])
    n = len(qids)
    out = []
    for w in ("idtrack", "followed", "once", "walk"):
        k = int((o[w].loc[sorted(qids), "kind"] == "right").sum())
        out.append(row(PART, "3.1", f"after.tools.successor.{w}_right", EXPERIMENT, "sealed", "count", k,
                       f"of the kept lines of task a of the sealed half whose gene record names a successor, those "
                       f"{WORDS[w]} answers right", _source((w,)), k=k, n=n))
    d, lo, hi = _paired(o, "idtrack", "followed", qids)
    out.append(row(PART, "3.1", "after.tools.successor.idtrack_minus_followed", EXPERIMENT, "sealed", "points",
                   points(d), "on the same lines, the share IDTrack on recorded links answers right less the share "
                   "the service followed answers right, paired", _source(("idtrack", "followed")), n=n,
                   low=points(lo), high=points(hi), interval="bootstrap over lineages"))
    return out


def no_successor(o) -> list:
    """Row 3.2."""
    qids = sorted(o["followed"].index[o["followed"]["successor"] == NONE])
    n = len(qids)
    out = []
    for w in ("walk", "followed", "once", "idtrack"):
        k = int((o[w].loc[qids, "got"] == "").sum())
        out.append(row(PART, "3.2", f"after.tools.no_successor.{w}_nothing", EXPERIMENT, "sealed", "count", k,
                       f"of the kept lines of task a of the sealed half whose gene record names no successor, those "
                       f"{WORDS[w]} answers with nothing", _source((w,)), k=k, n=n))
    i = o["idtrack"].loc[qids]
    named = i[i["got"] != ""]
    out.append(row(PART, "3.2", "after.tools.no_successor.idtrack_names_gene", EXPERIMENT, "sealed", "count",
                   len(named), "of the same lines, those IDTrack on recorded links answers with a gene",
                   _source(("idtrack",)), k=len(named), n=n))
    transcript = named[named["tier"] == "transcript"]
    equal = sum(set(g.split(",")) == set(x for x in (t or "").split(",") if x)
                for g, t in zip(transcript["got"], transcript["tier2_genes"]))
    parts = (
        ("transcript_tier", len(transcript), len(named), "of those answers, the ones on lines where Ensembl's record "
         "of transcripts and translations gives the answer"),
        ("transcript_tier.equal_to_walk", equal, len(transcript), "of those, the ones equal to the genes the walk of "
         "that tier reaches"),
        ("gene_tier", int((named["tier"] == "gene").sum()), len(named), "of those answers, the ones on lines where "
         "the gene record as the walk follows it gives the answer"),
        ("id_not_in_annotation", int((named["tier"] == "none").sum()), len(named), "of those answers, the ones on "
         "lines whose id the annotation file of its release lacks"),
        ("undetermined", int((named["kind"] == "undetermined").sum()), len(named), "of those answers, the ones the "
         "truth leaves undetermined (a gene lies at the old id's place)"),
        ("another_gene", int(named["kind"].str.startswith("wrong").sum()), len(named), "of those answers, the ones "
         "the truth judges wrong"),
    )
    for name, k, n_, definition in parts:
        out.append(row(PART, "3.2", f"after.tools.no_successor.idtrack_names_gene.{name}", EXPERIMENT, "sealed",
                       "count", k, definition, _source(("idtrack",)), k=k, n=n_))
    return out


def decided(o) -> list:
    """Row 3.3."""
    from idtrack_reproducibility.experiments.tools import score as TS

    out = []
    for w in ("idtrack", "followed"):
        d = o[w][(o[w]["kind"] == "right") | o[w]["kind"].str.startswith("wrong")]
        right = (d["kind"] == "right").astype(int).to_numpy()
        lo, hi, _, _ = TS.boot(d["unit"].tolist(), right, [1] * len(d), [1] * len(d), REPS, seed=SEED)
        out.append(row(PART, "3.3", f"after.tools.decided.{w}_right", EXPERIMENT, "sealed", "share",
                       share(int(right.sum()), len(d)), f"of the kept lines of task a of the sealed half whose truth "
                       f"decides the answer of {WORDS[w]} (right, or wrong in any way; undetermined left out), the "
                       f"share right", _source((w,)), k=int(right.sum()), n=len(d), low=lo, high=hi,
                       interval="bootstrap over lineages"))
    return out


def default_call(o) -> list:
    """Row 3.4."""
    import pandas as pd

    from idtrack_reproducibility.experiments.tools import score as TS

    d = o["default"]
    right = (d["kind"] == "right").astype(int).to_numpy()
    _, _, lo, hi = TS.boot(d["unit"].tolist(), right, [1] * len(d), [1] * len(d), REPS, seed=SEED)
    other = int((d["kind"] == "wrong_other").sum())
    answers_rel = f"experiments/tools/runs/{_route('default')}/{ORGANISM}/answers/shard_0_of_1.0.parquet"
    a = pd.read_parquet(data_root() / answers_rel)
    a = a[a["view"] == "best"].set_index("qid")
    cls = a["flags"].reindex(d.index).map(lambda x: json.loads(x).get("answer_class", "") if isinstance(x, str)
                                          else "").str.split("/").str[0]
    beyond = (d["successor"] == NONE) & (d["got"] != "") & (d["tier"] != "gene")
    counts = collections.Counter(CLASSES.get(c, "other") for c in cls[beyond])
    source = _source(("default",)) + "; " + answers_rel
    out = [row(PART, "3.4", "after.tools.default.right", EXPERIMENT, "sealed", "share", share(int(right.sum()), len(d)),
               "of the kept lines of task a of the sealed half, the share IDTrack's default call answers right",
               _source(("default",)), k=int(right.sum()), n=len(d), low=lo, high=hi,
               interval="bootstrap over lineages"),
           row(PART, "3.4", "after.tools.default.another_gene", EXPERIMENT, "sealed", "count", other,
               "of the same lines, those IDTrack's default call answers with another gene", _source(("default",)),
               k=other, n=len(d)),
           row(PART, "3.4", "after.tools.default.beyond_record", EXPERIMENT, "sealed", "count", int(beyond.sum()),
               "of the same lines, those whose gene record names no successor, on which the gene record's own tier "
               "gives no gene (the record of transcripts and translations, or an id the annotation file lacks, "
               "decides them), and that the default call answers with a gene", source, k=int(beyond.sum()),
               n=len(d))]
    recorded = o["idtrack"]["got"].reindex(d.index)
    only = int(((d["got"] != "") & (recorded == "")).sum())
    out.append(row(PART, "3.4", "after.tools.default.beyond_recorded_links", EXPERIMENT, "sealed", "count", only,
                   "of the same lines, those the default call answers with a gene and IDTrack on recorded links "
                   "answers with nothing", source + "; " + _source(("idtrack",)), k=only, n=len(d)))
    for name in list(CLASSES.values()) + ["other"]:
        words = {"tie": "of those answers, the ties (a stored tie keeps no note of what it rests on)",
                 "other": "of those answers, the ones of any other class"}.get(
            name, f"of those answers, the ones whose stored answer carries the class of the note {name}")
        out.append(row(PART, "3.4", f"after.tools.default.beyond_record.{name}", EXPERIMENT, "sealed", "count",
                       counts[name], words, source, k=counts[name], n=int(beyond.sum())))
    return out


def weighted(o) -> list:
    """Row 3.5: the lines of family A1 (the sample drawn per cell of the population), each cell weighted by its
    population over the lines it holds; the cells of ids current at G's release (distance 0) left out. The lines of
    the hard cases (family A*) are drawn without cells and cannot be weighted to a population."""
    import numpy as np

    from idtrack_reproducibility.experiments.tools import lines as TL
    from idtrack_reproducibility.families.g import sets as GS

    with open(data_root() / A1_MANIFEST, encoding="utf-8") as fh:
        allocation = json.load(fh)["allocation"]
    population = {c: v[0] for c, v in allocation.items() if c.split("|")[1] != "0-0"}
    cell_of = GS.cell_function("a1", ORGANISM)
    cells = {q["qid"]: cell_of(q) for q in TL.g_lines(ORGANISM)
             if q.get("tier") == "web" and (q.get("set") or "").startswith("g_a1")}
    words = ("followed", "idtrack", "once")
    base = o["followed"]
    qids = sorted(q for q in base.index if cells.get(q) in population)
    unit = base.loc[qids, "unit"].to_numpy()
    cell = np.array([cells[q] for q in qids])
    right = {w: (o[w].loc[qids, "kind"] == "right").astype(int).to_numpy() for w in words}
    order = sorted(set(cell))
    weight = np.array([population[c] for c in order], float)

    def estimate(n, k):
        return float((weight * k / n).sum() / weight.sum())

    per = []  # per cell: each unit's lines and lines right per route
    for c in order:
        m = cell == c
        u, inv = np.unique(unit[m], return_inverse=True)
        per.append((np.bincount(inv), {w: np.bincount(inv, right[w][m]) for w in words}))
    n_c = np.array([p[0].sum() for p in per], float)
    est = {w: estimate(n_c, np.array([p[1][w].sum() for p in per], float)) for w in words}
    rng = np.random.default_rng(SEED)
    draws = {w: np.zeros(REPS) for w in words}
    for b in range(REPS):
        n_b, k_b = [], {w: [] for w in words}
        for lines, rights in per:
            i = rng.integers(0, len(lines), len(lines))
            n_b.append(lines[i].sum())
            for w in words:
                k_b[w].append(rights[w][i].sum())
        for w in words:
            draws[w][b] = estimate(np.array(n_b, float), np.array(k_b[w], float))
    source = _source(words) + f"; {A1_MANIFEST}: allocation; families/g (the lines of G, `tools.lines.g_lines`)"
    out = []
    for w in words:
        lo, hi = np.quantile(draws[w], [0.025, 0.975])
        out.append(row(PART, "3.5", f"after.tools.weighted.{w}_right", EXPERIMENT, "sealed", "share", est[w],
                       f"of the kept lines of task a of the sealed half drawn by family A1 (ids retired at G's "
                       f"release), the share {WORDS[w]} answers right, each cell of A1's allocation weighted by its "
                       f"population over the lines it holds", source, n=len(qids), low=lo, high=hi,
                       interval="bootstrap over lineages within cells"))
    diff = draws["idtrack"] - draws["followed"]
    lo, hi = np.quantile(diff, [0.025, 0.975])
    out.append(row(PART, "3.5", "after.tools.weighted.idtrack_minus_followed", EXPERIMENT, "sealed", "points",
                   points(est["idtrack"] - est["followed"]), "the weighted share IDTrack on recorded links answers "
                   "right less the weighted share the service followed answers right, on the same lines", source,
                   n=len(qids), low=points(lo), high=points(hi), interval="bootstrap over lineages within cells"))
    return out


def rows() -> list:
    """Every row of part 5.3."""
    o = outcomes()
    return successor(o) + no_successor(o) + decided(o) + default_call(o) + weighted(o)
