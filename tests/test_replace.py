"""A published set or selection replaced by its subset and moved out of the listings (families/replace.py)."""
import gzip
import json
import os
import tomllib

import pytest

from idtrack_reproducibility import manifests as MF
from idtrack_reproducibility.families import common as C
from idtrack_reproducibility.families import lines as L
from idtrack_reproducibility.families import replace as R

ORG = "sus_scrofa"
KEEP = "x_kept_.+"


def line(qid, stratum, note=""):
    return dict(qid=qid, family="x", stratum=stratum, kind="k", id=qid, expect=[], note=note)


@pytest.fixture
def sets(data_root):
    """A base set with lines of a kept and of a dropped stratum, a revision of each, a clean later revision."""
    L.publish("x", ORG, "x_v1", [line("q1", "x_kept_a"), line("q2", "x_dropped"), line("q3", "x_kept_b", "é")],
              "base", __file__, fmt="jsonl.gz")
    L.publish("x", ORG, "x_r1", [line("q2", "x_dropped", "r"), line("q3", "x_kept_b", "r")], "revision", __file__,
              revises=["x_v1"], fmt="jsonl.gz")
    L.publish("x", ORG, "x_r2", [line("q1", "x_kept_a", "r2")], "revision", __file__, revises=["x_v1", "x_r1"],
              fmt="jsonl.gz")
    return data_root


def raw_lines(name):
    with gzip.open(L._set_file(L.query_dir("x", ORG), name), "rt", encoding="utf-8", newline="") as fh:
        return list(fh)


def test_a_subset_keeps_the_lines_of_the_pattern_byte_for_byte_and_in_order(sets):
    src = L.manifest("x", ORG, "x_v1")
    m = R.subset("x", ORG, "x_v1", "x_v2", KEEP)
    assert raw_lines("x_v2") == [r for r in raw_lines("x_v1") if json.loads(r)["stratum"] != "x_dropped"]
    assert m["n"] == 2 and m["counts"] == {"x_kept_a": 1, "x_kept_b": 1}
    assert m["subset_of"] == dict(name="x_v1", sha256=src["sha256"], pattern=KEEP, whole=False)
    assert m["seq"] > L.manifest("x", ORG, "x_r2")["seq"]
    with pytest.raises(SystemExit, match="never rewritten"):
        R.subset("x", ORG, "x_v1", "x_v2", KEEP)
    # the same lines make the same file, whenever it is written
    first = L.sha256(L._set_file(L.query_dir("x", ORG), "x_v2"))
    R.subset("x", ORG, "x_v1", "x_v9", KEEP)
    assert L.sha256(L._set_file(L.query_dir("x", ORG), "x_v9")) == first
    head = open(L._set_file(L.query_dir("x", ORG), "x_v9"), "rb").read(10)
    assert head[4:8] == bytes(4) and not head[3] & 0x08  # no time, no file name in the gzip header


def test_a_chain_is_replaced_in_its_order_and_moved_out_of_the_listing(sets):
    for src, new in (("x_v1", "x_v2"), ("x_r1", "x_r3"), ("x_r2", "x_r4")):
        R.subset("x", ORG, src, new, KEEP)
    # a revision's subset revises the subsets; a revision that keeps every line says so
    assert L.manifest("x", ORG, "x_r3")["revises"] == ["x_v2"]
    assert L.manifest("x", ORG, "x_r4")["revises"] == ["x_v2", "x_r3"]
    assert L.manifest("x", ORG, "x_r4")["subset_of"]["whole"] is True
    rows = [R.move("x", ORG, "set", n) for n in ("x_v1", "x_r1", "x_r2")]
    assert L.set_names("x", ORG) == ["x_v2", "x_r3", "x_r4"]
    got, _, _ = L.load("x", ORG)
    assert {r["qid"]: (r["stratum"], r["note"]) for r in got} == {"q1": ("x_kept_a", "r2"), "q3": ("x_kept_b", "r")}
    assert [r["replaced_by"] for r in rows] == ["x_v2", "x_r3", "x_r4"] and all(r["pattern"] == KEEP for r in rows)
    assert all(r["sha256"] == r["sha256_moved"] for r in rows)
    moved = os.path.join(C.family_dir("x"), rows[0]["moved_to"])
    assert os.path.exists(moved) and os.path.exists(moved.replace(".jsonl.gz", ".manifest.json"))
    # a second run does nothing; the record holds one row per move
    assert R.move("x", ORG, "set", "x_v1") == rows[0]
    assert len(R.read_record("x")) == 3


def test_a_move_refuses_a_destination_that_exists(sets):
    there = os.path.join(C.family_dir("x"), "sets_replaced", ORG)
    os.makedirs(there)
    open(os.path.join(there, "x_r2.jsonl.gz"), "w").close()
    with pytest.raises(SystemExit, match="holds it already"):
        R.move("x", ORG, "set", "x_r2")
    assert "x_r2" in L.set_names("x", ORG) and not R.read_record("x")


def test_a_revision_whose_qid_is_left_out_of_the_new_base_is_refused(sets):
    R.subset("x", ORG, "x_v1", "x_v2", "x_kept_a")
    with pytest.raises(SystemExit, match="only published qids"):
        R.subset("x", ORG, "x_r1", "x_r3", "x_kept_.+")


def test_a_selection_is_replaced_by_its_subset(data_root):
    import pyarrow as pa
    import pyarrow.parquet as pq
    d = L.panel_dir("x", ORG)
    os.makedirs(d)
    pq.write_table(pa.table(dict(qid=["q1", "q2", "q3"], h=[1, 2, 3], stratum=["x_kept_a", "x_dropped", "x_kept_b"],
                                 why=["sample", "sample", "failure"])), os.path.join(d, "modest_v1.parquet"))
    json.dump(dict(name="modest_v1", kind="modest", n=3, counts={"x_dropped": 1, "x_kept_a": 1, "x_kept_b": 1},
                   by_reason={"sample": 2, "failure": 1}, lines_per_stratum={"x_dropped": 9, "x_kept_a": 5, "x_kept_b": 7},
                   sha256=L.sha256(os.path.join(d, "modest_v1.parquet"))), open(os.path.join(d, "modest_v1.manifest.json"), "w"))
    m = R.subset_selection("x", ORG, "modest_v1", "modest_v2", KEEP)
    assert L.panel_qids("x", ORG, "modest_v2") == {"q1", "q3"}
    assert m["counts"] == {"x_kept_a": 1, "x_kept_b": 1} and m["by_reason"] == {"failure": 1, "sample": 1}
    assert m["lines_per_stratum"] == {"x_kept_a": 5, "x_kept_b": 7} and m["subset_of"]["whole"] is False
    R.move("x", ORG, "selection", "modest_v1")
    assert L.panel_names("x", ORG) == ["modest_v2"]


def test_no_published_area_reaches_the_replaced_sets(data_root):
    """The folders of replaced sets and selections lie outside every area of the repository's manifests."""
    from idtrack_reproducibility.check import ROOT
    areas = tomllib.load(open(os.path.join(ROOT, "manifests", "areas.toml"), "rb"))["area"]
    for fam in ("d", "g"):
        for f in ("sets_replaced/o/s.jsonl.gz", "panels_replaced/o/p.parquet", "queries/o/s.jsonl.gz", "replaced.tsv"):
            p = data_root / "families" / fam / f
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("x")
    reached = {rel for a in areas for rel, _ in MF.walk(str(data_root), a)}
    assert not {r for r in reached if "_replaced/" in r}
    assert {"families/d/queries/o/s.jsonl.gz", "families/g/queries/o/s.jsonl.gz",
            "families/d/replaced.tsv", "families/g/replaced.tsv"} <= reached
