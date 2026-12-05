"""The strata a family measures (`families/measured.py`) on a small invented family (`zz`) in an invented data root:
its published sets hold a stratum it measures (s1) and one it does not (s2). Checks: the named strata of its sets
are the measured ones; the panel and the modest selection draw none of s2 (also not from an earlier selection that
holds them); a family without the declaration measures every stratum; sets that hold no measured stratum are refused;
family D's declaration holds every stratum its generators make, and family G's those of the sets it draws."""
import re

import pytest

from idtrack_reproducibility import modest
from idtrack_reproducibility.families import lines as L
from idtrack_reproducibility.families import measured as M
from idtrack_reproducibility.families import panel as P

F, O = "zz", "sus_scrofa"


def line(i, st):
    return dict(qid=f"zz|{st}|{i}", kind="k", stratum=st, id=f"X{i}", from_release=None, to_release=115,
                final_database=None, strategy="best", rule="set", cmp="versioned", expect=["G1"], broad=None, unit=f"u{i}")


@pytest.fixture
def family(data_root, monkeypatch):
    L.publish(F, O, "v1", [line(i, "s1") for i in range(30)] + [line(i, "s2") for i in range(20)], "invented", __file__)
    L.publish(F, O, "v2", [line(i, "s2") for i in range(20, 25)], "invented, the unmeasured stratum only", __file__)
    monkeypatch.setattr(M, "pattern", lambda f: re.compile(r"s1") if f == F else None)
    return data_root


def test_the_strata_of_the_sets_are_the_measured_ones(family):
    assert M.strata(F, O) == ["s1"] and M.strata(F, O, ["v1"]) == ["s1"]
    assert M.measures(F, "s1") and not M.measures(F, "s2") and M.measures("other", "s2")
    assert M.strata("other", O) is None  # no declaration: every stratum
    with pytest.raises(SystemExit):
        M.strata(F, O, ["v2"])
    got = L.load(F, O, ["v1"], M.strata(F, O, ["v1"]))[0]
    assert {q["stratum"] for q in got} == {"s1"} and len(got) == 30


def test_the_panel_and_the_modest_selection_draw_the_measured_strata_only(family, monkeypatch):
    assert modest.stratum_sizes(F, O) == {"s1": 30}
    m = P.build(F, O, folders=[], per_stratum=10, kind="modest")
    assert set(m["counts"]) == {"s1"} and set(m["lines_per_stratum"]) == {"s1"}
    assert all(q.startswith("zz|s1|") for q in L.panel_qids(F, O, "modest_v1"))
    assert M.strata(F, O, ["modest_v1"]) == ["s1"]
    # an earlier selection made before the family measured fewer strata: its lines of s2 join no later one
    monkeypatch.setattr(M, "pattern", lambda f: None)
    P.build(F, O, folders=[], per_stratum=40, kind="panel")
    assert any(q.startswith("zz|s2|") for q in L.panel_qids(F, O, "panel_v1"))
    monkeypatch.setattr(M, "pattern", lambda f: re.compile(r"s1") if f == F else None)
    m = P.build(F, O, folders=[], per_stratum=40, kind="panel")
    assert m["name"] == "panel_v2" and not any(q.startswith("zz|s2|") for q in L.panel_qids(F, O, "panel_v2"))


def test_the_lines_of_the_measured_strata_per_set(family):
    assert M.lines_per_set(F, [O]) == [("v1", O, 30), ("v2", O, 0)]


def test_family_d_measures_the_strata_its_generators_make():
    from idtrack_reproducibility.families.d import gen_d2, gen_d3, gen_d4
    p = re.compile(M.importlib.import_module("idtrack_reproducibility.families.d").MEASURED)
    made = [f"d2_synth_{s}_{n}" for s in gen_d2.SIZES for n, _ in gen_d2.NOISE]
    made += ["d2_synth_names_500", "d2_synth_names_all", "d2_synth_versioned_500"]
    made += [f"d3_{s}_{v}" for s in gen_d3.SOURCES for v in ("from", "default")]
    made += [f"d4_{c}" for c in list(gen_d4.CATEGORIES) + ["missing", "nothing", "issue85"]]
    assert all(p.fullmatch(s) for s in made), [s for s in made if not p.fullmatch(s)]
    assert not any(p.fullmatch(s) for s in ("d2_other", "d3_other_from", "d5_x"))


def test_family_g_measures_the_strata_of_the_sets_it_draws():
    from idtrack_reproducibility.families.g import sets
    p = re.compile(M.importlib.import_module("idtrack_reproducibility.families.g").MEASURED)
    assert all(p.fullmatch(f"g_{g}_any_stratum") for g in sets.FAMILIES)
    assert not p.fullmatch("g_x_any_stratum")
