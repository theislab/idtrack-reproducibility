"""The routes the authors composed, in every experiment (`experiments/composed.py`; docs/fold.md, "Which half each
stated number reads", point 3): every route is classed, and on made-up rows no published file of an experiment holds a
held-out row of a route that is IDTrack's or composed."""
import ast
import csv
import importlib
import os
import re

import pandas as pd
import pytest

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO

EXPERIMENTS = os.path.dirname(os.path.abspath(CO.__file__))
PACKAGE = "idtrack_reproducibility.experiments"
HALVES = ("open", "sealed", "both")
ORG = "homo_sapiens"
IDTRACK_ROUTE = "idtrack_made_up"

# The experiments that score no route of their own: each row they write is IDTrack's (its rules, its answers, its
# agreement with the record) or reads no answer at all, so no route is to be classed there.
NO_ROUTES = {"contests": "the rules in force and the challengers of IDTrack's engine, every row IDTrack's",
             "reliability": "IDTrack's answers by the kind of statement that decided them",
             "record": "Ensembl's record against IDTrack's answers; the joins' pairs read through `joins.pairs`",
             "practice": "the articles' own rules on their own inputs, no answer of IDTrack"}
# Module-level names that list routes (`ROUTES`, `<KIND>_ROUTES`, the fine-tuning's arms, the portal's policies).
ROUTE_LISTS = re.compile(r"^([A-Z]+_)*ROUTES$|^ARMS$|^POLICIES$")


def experiments():
    return sorted(d for d in os.listdir(EXPERIMENTS)
                  if os.path.isfile(os.path.join(EXPERIMENTS, d, "steps.py")))


def modules(name):
    """The modules of an experiment, as (module name, its syntax tree)."""
    base = os.path.join(EXPERIMENTS, name)
    for root, _, files in os.walk(base):
        for f in sorted(files):
            if f.endswith(".py"):
                path = os.path.join(root, f)
                rel = os.path.relpath(path[:-3], EXPERIMENTS).replace(os.sep, ".")
                yield f"{PACKAGE}.{rel}", ast.parse(open(path).read())


def assigned(tree, pattern):
    """{name: value node} of the module-level assignments whose name matches `pattern`."""
    out = {}
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for t in node.targets:
                if isinstance(t, ast.Name) and re.search(pattern, t.id):
                    out[t.id] = node.value
    return out


def declarations(name):
    """[(module, its ROUTE_SOURCES)] of an experiment, every module that declares one."""
    return [(m, importlib.import_module(m).ROUTE_SOURCES) for m, tree in modules(name)
            if "ROUTE_SOURCES" in assigned(tree, r"^ROUTE_SOURCES$")]


def entries(declared):
    """[(route, sources)] of a declaration: a task's routes (`<task>:<route>`, or {task: {route: sources}}) by route."""
    out = []
    for k, v in declared.items():
        out += entries(v) if isinstance(v, dict) else [(k.split(":", 1)[-1], v)]
    return out


def flat(declared):
    return dict(entries(declared))


def listed(value):
    """The route names a module-level list of routes holds: its strings (a pair's first name); of a dict, the routes
    its lists hold ({task: [route, ...]}), else its keys ({route: how it is read})."""
    try:
        v = ast.literal_eval(value)
    except ValueError:
        return []
    if isinstance(v, dict):
        lists = all(isinstance(x, list) for x in v.values())
        v = [x for vs in v.values() for x in vs] if lists else list(v)
    return [x[0] if isinstance(x, tuple) else x for x in v if isinstance(x, (str, tuple))]


@pytest.mark.parametrize("name", experiments())
def test_every_route_of_every_experiment_is_classed(name):
    """Every experiment declares the sources of its routes where they are defined, or scores no route of its own;
    every declared route is one source, composed or IDTrack's; every route its modules list is declared or IDTrack's
    by name."""
    decl = declarations(name)
    assert bool(decl) != (name in NO_ROUTES), name
    routes = {}
    for _, d in decl:
        routes.update(flat(d))
    for route, sources in routes.items():
        assert CO.kind(sources) in CO.KINDS, (name, route)
    for _, tree in modules(name):
        for const, value in assigned(tree, ROUTE_LISTS.pattern).items():
            for route in listed(value):
                assert route.startswith(CO.IDTRACK) or route in routes, (name, const, route)


def test_the_rule_classes_by_sources():
    assert CO.kind(("ensembl",)) == "one_source" and CO.kind(("ensembl", "ensembl")) == "one_source"
    assert CO.kind(("ensembl", "hgnchelper")) == "composed" and CO.kind(("idtrack", "tutorial")) == "idtrack"
    assert CO.kind_of({}, "idtrack_any_label") == "idtrack"
    with pytest.raises(KeyError):
        CO.kind_of({}, "a_route_nobody_declared")
    with pytest.raises(ValueError):
        CO.kind(())


def test_the_composed_routes_known_by_the_rule():
    """The routes that draw on more than one source, by each experiment's declaration."""
    composed = set()
    for name in experiments():
        for module, d in declarations(name):
            composed |= {f"{name}:{r}" for r, s in entries(d) if CO.kind(s) == "composed"}
    for route in ("uc_gwas:composite", "uc_gwas:composite_alive", "uc_gwas:id_then_committee", "uc_lists:two_line",
                  "knowledge:two_line", "expression_twice:recipe", "uc_models:two_line", "recount:hybrid_seurat",
                  "recount:hybrid_hgnchelper", "recount:hybrid_limma", "joins:recipe", "integration:hybrid",
                  "authority_record:updater"):
        assert route in composed, route
    for route in ("portal:symbol_exact", "tools:recipe", "uc_lncrna:two_line", "rebuild:cascade",
                  "vocabularies:recipe", "recount:hybrid_exact_symbol"):
        assert route not in composed, route


# --- made-up rows through each experiment's own writer -----------------------------------------------------------

def _rows(routes, **extra):
    """One made-up row per route and half, with a count."""
    return [dict(route=r, n=1, **extra, **{"fold": h}) for r in routes for h in HALVES]


def _read(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _check(published, sealed, half="fold", names=("route",)):
    """No published row is a held-out row (`fold.held_out`) that names a sealed route."""
    bad = [r for r in published if FO.held_out(r[half], r.get("organism") or ORG)
           and any(sealed(r[c]) for c in names if r.get(c))]
    assert not bad, bad[:3]


def _routes(declared):
    return sorted(flat(declared)) + [IDTRACK_ROUTE]


def test_uc_gwas_publishes_no_held_out_row_of_a_sealed_route(tmp_path):
    from idtrack_reproducibility.experiments.uc_gwas import routes as R
    from idtrack_reproducibility.experiments.uc_gwas import score as S
    t = pd.DataFrame([dict(r, scope=r.pop("fold")) for r in _rows(_routes(R.ROUTE_SOURCES))])
    S.write_summaries({"rates": t}, str(tmp_path))
    _check(_read(tmp_path / "rates.tsv"), S.sealed, half="scope")
    assert len(_read(tmp_path / "rates_sealed.tsv")) > 0


def test_uc_lists_publishes_no_held_out_row_of_a_sealed_route(tmp_path):
    from idtrack_reproducibility.experiments.uc_lists import routes as RT
    from idtrack_reproducibility.experiments.uc_lists import score as S
    S.write_halves(_rows(_routes(RT.ROUTE_SOURCES), organism=ORG), str(tmp_path / "t.tsv"))
    _check(_read(tmp_path / "t.tsv"), S.sealed)


def test_portal_publishes_no_held_out_row_of_a_sealed_policy(tmp_path):
    from idtrack_reproducibility.experiments.portal import score as S
    rows = [dict(policy=p, half=h, fold=h, organism=ORG, n=1) for p in _routes(S.ROUTE_SOURCES) for h in HALVES]
    S.write_twins(str(tmp_path / "t.tsv"), rows, lambda r: S.sealed(r["policy"]))
    _check(_read(tmp_path / "t.tsv"), S.sealed, half="half", names=("policy",))


def test_crossmodal_publishes_no_held_out_row_of_a_sealed_route(tmp_path):
    from idtrack_reproducibility.experiments.crossmodal import common as C
    for task in sorted({k.split(":", 1)[0] for k in C.ROUTE_SOURCES}):
        routes = sorted(k.split(":", 1)[1] for k in C.ROUTE_SOURCES if k.startswith(task + ":"))
        df = pd.DataFrame([dict(route=r, half=h, n=1) for r in routes for h in HALVES])
        path = str(tmp_path / f"{task}.tsv")
        C.write_halves(df, path, C.sealed_mask(df, task))
        _check(_read(path), lambda r, task=task: C.sealed(task, r), half="half")


def test_recount_publishes_no_held_out_row_of_a_sealed_route_or_baseline(tmp_path):
    from idtrack_reproducibility.experiments.recount import routes as RO
    from idtrack_reproducibility.experiments.recount import score as S
    routes = _routes(RO.ROUTE_SOURCES)
    t = pd.DataFrame([dict(route=r, baseline=b, fold=h, n=1) for r in routes for b in ("", "release_aware",
                                                                                       "hybrid_limma")
                      for h in HALVES])
    S.write_twins(t, str(tmp_path / "t.tsv"), ORG)
    _check(_read(tmp_path / "t.tsv"), S.sealed, names=("route", "baseline"))


def test_knowledge_publishes_no_held_out_row_of_a_sealed_route_or_pair(tmp_path):
    from idtrack_reproducibility.experiments.knowledge import score as S
    routes = _routes(S.ROUTE_SOURCES)
    rates = pd.DataFrame(_rows(routes))
    S.write_halves(rates, str(tmp_path / "rates.tsv"))
    _check(_read(tmp_path / "rates.tsv"), S.sealed)
    paired = pd.DataFrame([dict(route=a, against=b, fold=h, n=1) for a in ("release_aware", IDTRACK_ROUTE)
                           for b in S.SYMBOL_ROUTES for h in HALVES])
    S.write_halves(paired, str(tmp_path / "paired.tsv"))
    _check(_read(tmp_path / "paired.tsv"), S.sealed, names=("route", "against"))


def test_expression_twice_publishes_no_held_out_row_of_a_sealed_route_or_reference(tmp_path):
    from idtrack_reproducibility.experiments.expression_twice import score as S
    routes = _routes(S.ROUTE_SOURCES)
    t = pd.DataFrame([dict(route=r, against=a, fold=h, n=1) for r in routes for a in ("walk", "recipe")
                      for h in HALVES])
    S.write_twins(t, str(tmp_path / "t.tsv"))
    _check(_read(tmp_path / "t.tsv"), S.sealed, names=("route", "against"))


def test_uc_models_publishes_no_held_out_row_of_a_sealed_route_or_arm(tmp_path):
    from idtrack_reproducibility.experiments.uc_models import arms as AR
    from idtrack_reproducibility.experiments.uc_models import geneformer as GF
    from idtrack_reproducibility.experiments.uc_models import portal as PO
    from idtrack_reproducibility.experiments.uc_models import routes as RT
    rows = _rows(_routes(GF.ROUTE_SOURCES) + ["control_3", "control (mean)"], organism=ORG)
    PO.write_halves(str(tmp_path / "t.tsv"), rows, lambda r: RT.sealed(r["route"], GF.ROUTE_SOURCES))
    _check(_read(tmp_path / "t.tsv"), lambda r: RT.sealed(r, GF.ROUTE_SOURCES))
    arms = [dict(arm=a, fold=h, organism=ORG) for a in AR.ARMS for h in HALVES]
    PO.write_halves(str(tmp_path / "arms.tsv"), arms, lambda r: AR.sealed(r["arm"]))
    _check(_read(tmp_path / "arms.tsv"), AR.sealed, names=("arm",))


def test_uc_lncrna_publishes_no_held_out_row_of_a_sealed_route_or_pair(tmp_path):
    from idtrack_reproducibility.experiments.uc_lncrna import routes as R
    from idtrack_reproducibility.experiments.uc_lncrna import score as SC
    rows = _rows(_routes(R.ROUTE_SOURCES)) + [dict(idtrack=IDTRACK_ROUTE, route="hgnc", fold=h) for h in HALVES]
    SC.write_halves(str(tmp_path / "t.tsv"), rows)
    _check(_read(tmp_path / "t.tsv"), R.sealed, names=("route", "idtrack"))


def test_tools_publishes_no_held_out_row_of_a_sealed_route_or_reference(tmp_path):
    from idtrack_reproducibility.experiments.tools import routes as RT
    from idtrack_reproducibility.experiments.tools import score as S
    t = pd.DataFrame([dict(route=r, reference=ref, half=h, organism=ORG, n=1) for r in _routes(RT.ROUTE_SOURCES)
                      for ref in ("walk", IDTRACK_ROUTE) for h in HALVES])
    S.write_halves(t, str(tmp_path / "t.tsv"))
    _check(_read(tmp_path / "t.tsv"), RT.sealed, half="half", names=("route", "reference"))


def test_rebuild_publishes_no_held_out_row_of_a_sealed_route(tmp_path):
    from idtrack_reproducibility.experiments.rebuild import judge as J
    J.write_halves(pd.DataFrame(_rows(_routes(J.ROUTE_SOURCES))), str(tmp_path / "t.tsv"), ORG)
    _check(_read(tmp_path / "t.tsv"), lambda r: CO.sealed(J.ROUTE_SOURCES, r))


def test_vocabularies_publishes_no_held_out_row_of_a_sealed_route(tmp_path):
    from idtrack_reproducibility.experiments.vocabularies import score as S
    rows = [dict(route=r, half=h, n=1) for r in _routes(S.ROUTE_SOURCES) for h in HALVES]
    S.write_twins(str(tmp_path / "t.tsv"), rows)
    _check(_read(tmp_path / "t.tsv"), lambda r: CO.sealed(S.ROUTE_SOURCES, r), half="half")


def test_the_other_experiments_seal_each_held_out_row_of_a_sealed_route():
    """The experiments whose writers take no table of routes: the predicate their writers read."""
    from idtrack_reproducibility.experiments.authority_record import score as AR
    from idtrack_reproducibility.experiments.joins import pairs as JP
    from idtrack_reproducibility.experiments.sequence import score as SQ
    from idtrack_reproducibility.experiments.uc_gwas import control as UC
    assert AR.sealed("retired", "updater") and not AR.sealed("symbols", "updater")
    assert AR.sealed("symbols", "release_aware", IDTRACK_ROUTE) and not AR.sealed("symbols", "release_aware")
    for route in _routes(JP.ROUTE_SOURCES):
        row = dict(route=route, stratum="fold:sealed", organism=ORG)
        assert JP.sealed_row(row) == CO.sealed(JP.ROUTE_SOURCES, route)
        assert not JP.sealed_row(dict(row, stratum="fold:open"))
    assert SQ.sealed("history") and SQ.headline_route("idtrack_inferred_exact") == "idtrack"
    assert SQ.headline_route("place_rule_reaches_gene_where_record_ends") == "place_rule"
    assert not SQ.sealed(SQ.headline_route("no_recorded_successor_aligned_no_gene"))
    assert UC.sealed("id_then_committee") and not UC.sealed("symbol_committee")
