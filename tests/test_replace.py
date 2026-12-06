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
    """The folders of replaced sets, selections and files lie outside every area of the repository's manifests; the
    records of the moves lie inside."""
    from idtrack_reproducibility.check import ROOT
    areas = tomllib.load(open(os.path.join(ROOT, "manifests", "areas.toml"), "rb"))["area"]
    files = ["replaced/families/d/runs/t/o/answers/shard_0_of_1.0.parquet", "replaced/hunts/reproduce/main/r.json",
             "hunts/replaced_files.tsv"]
    for fam in ("d", "g"):
        files += [f"families/{fam}/{f}" for f in ("sets_replaced/o/s.jsonl.gz", "panels_replaced/o/p.parquet",
                                                  "queries/o/s.jsonl.gz", "replaced.tsv", "replaced_files.tsv")]
    for f in files:
        p = data_root / f
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text("x")
    reached = {rel for a in areas for rel, _ in MF.walk(str(data_root), a)}
    assert not {r for r in reached if "_replaced/" in r or r.startswith("replaced/")}
    assert {"families/d/queries/o/s.jsonl.gz", "families/g/queries/o/s.jsonl.gz", "families/d/replaced.tsv",
            "families/g/replaced.tsv", "families/d/replaced_files.tsv", "families/g/replaced_files.tsv",
            "hunts/replaced_files.tsv"} <= reached


@pytest.fixture
def scored(sets):
    """A scored folder judged on x_v2 (q1, q3 and q4, a line the judge excludes): two answer parts, one with a row of
    q2, which no set the folder is judged on publishes, and an explain file."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    R.subset("x", ORG, "x_v1", "x_v2", KEEP)
    L.publish("x", ORG, "x_r9", [dict(line("q4", "x_kept_a"), excluded="revised:x")], "revision", __file__,
              fmt="jsonl.gz")
    run = sets / "families" / "x" / "runs" / "t" / ORG
    (run / "answers").mkdir(parents=True)
    (run / "run.json").write_text(json.dumps(dict(family="x", organism=ORG, sets={"x_v2": "", "x_r9": ""})))
    tab = lambda qs: pa.table(dict(qid=qs, view=["all"] * len(qs), seconds=[0.5] * len(qs)))  # noqa: E731
    pq.write_table(tab(["q1", "q2", "q4", "q2"]), run / "answers" / "shard_0_of_2.0.parquet", compression="zstd")
    pq.write_table(tab(["q3"]), run / "answers" / "shard_1_of_2.0.parquet", compression="zstd")
    with gzip.open(run / "explain_wrong.jsonl.gz", "wt") as fo:
        fo.write(json.dumps(dict(qid="q2", why="a")) + "\n" + json.dumps(dict(qid="q3", why="b")) + "\n")
    return run


def test_a_folders_files_keep_the_rows_of_its_published_lines(scored, data_root):
    import pyarrow.parquet as pq
    rel = os.path.relpath(scored, data_root)
    part, clean = (scored / "answers" / f"shard_{i}_of_2.0.parquet" for i in (0, 1))
    before, clean_sha = L.sha256(part), L.sha256(clean)
    rows = R.keep_rows(rel)
    assert [r["path"] for r in rows] == [f"{rel}/answers/shard_0_of_2.0.parquet", f"{rel}/explain_wrong.jsonl.gz"]
    # the kept rows in their order, the same schema and compression; the lines the judge excludes are kept
    assert pq.read_table(part).column("qid").to_pylist() == ["q1", "q4"]
    assert pq.ParquetFile(part).metadata.row_group(0).column(0).compression == "ZSTD"
    assert pq.read_schema(part) == pq.read_schema(data_root / rows[0]["moved_to"])
    assert L.sha256(clean) == clean_sha  # a file that holds only published lines stays as it is
    # the source moved whole and unchanged, out of every area; the record holds both hashes and the counts
    assert rows[0]["moved_to"] == f"replaced/{rel}/answers/shard_0_of_2.0.parquet"
    assert rows[0]["sha256"] == rows[0]["sha256_moved"] == before == L.sha256(data_root / rows[0]["moved_to"])
    assert (rows[0]["rows"], rows[0]["rows_kept"], rows[0]["sha256_kept"]) == (4, 2, L.sha256(part))
    with gzip.open(scored / "explain_wrong.jsonl.gz", "rt") as fh:
        assert [json.loads(x)["qid"] for x in fh] == ["q3"]
    head = open(scored / "explain_wrong.jsonl.gz", "rb").read(10)
    assert head[4:8] == bytes(4) and not head[3] & 0x08
    assert len(R.read_files_record(rel)) == 2 and os.path.exists(data_root / "families" / "x" / "replaced_files.tsv")
    # done once: a second run cuts nothing and records nothing
    assert R.keep_rows(rel) == [] and len(R.read_files_record(rel)) == 2


def test_a_file_moved_whole_is_written_again_by_its_command(data_root):
    rel = "hunts/reproduce/main/readings_all.json"
    p = data_root / rel
    p.parent.mkdir(parents=True)
    p.write_text("old")
    with pytest.raises(SystemExit, match="--by"):
        R.move_file(rel, "")
    row = R.move_file(rel, "the hunts' readings again", "a word of the record")
    assert not p.exists() and (data_root / "replaced" / rel).read_text() == "old"
    assert row["sha256"] == row["sha256_moved"] and row["replaced_by"] == "the hunts' readings again"
    assert R.read_files_record(rel)[0]["note"] == "a word of the record"
    assert os.path.exists(data_root / "hunts" / "replaced_files.tsv")
    p.write_text("new")  # written again by its command: a second move does nothing
    assert R.move_file(rel, "the hunts' readings again") == R.read_files_record(rel)[0] and p.read_text() == "new"


def test_a_file_reached_through_a_link_is_never_moved(data_root, tmp_path):
    outside = tmp_path / "store" / "hunts"
    outside.mkdir(parents=True)
    (outside / "r.json").write_text("x")
    data_root.mkdir(parents=True, exist_ok=True)
    os.symlink(outside, data_root / "hunts")
    with pytest.raises(SystemExit, match="through a link"):
        R.move_file("hunts/r.json", "again")
    assert (outside / "r.json").read_text() == "x" and not (data_root / "replaced").exists()


def test_keep_rows_stops_on_a_kept_part_a_stopped_run_left(scored, data_root):
    """A run stopped between moving a part and renaming its kept rows leaves `<part>.tmp` and no file under the part's
    name: the next run stops, naming it, and moves and records nothing."""
    rel = os.path.relpath(scored, data_root)
    (scored / "answers" / "shard_0_of_2.0.parquet.tmp").write_bytes(b"kept rows")
    with pytest.raises(SystemExit, match=r"shard_0_of_2\.0\.parquet\.tmp"):
        R.keep_rows(rel)
    assert not (data_root / "replaced").exists() and R.read_files_record(rel) == []


def test_keep_rows_stops_on_a_moved_file_the_record_does_not_name(scored, data_root):
    """A run stopped between moving a file and recording it leaves a file under `replaced/<folder>` that the record
    does not name: the next run stops, naming it, and cuts nothing."""
    rel = os.path.relpath(scored, data_root)
    moved = data_root / "replaced" / rel / "answers" / "shard_0_of_2.0.parquet"
    moved.parent.mkdir(parents=True)
    moved.write_bytes(b"the whole part")
    before = L.sha256(scored / "answers" / "shard_0_of_2.0.parquet")
    with pytest.raises(SystemExit, match=f"replaced/{rel}/answers/shard_0_of_2.0.parquet"):
        R.keep_rows(rel)
    assert L.sha256(scored / "answers" / "shard_0_of_2.0.parquet") == before and R.read_files_record(rel) == []


def test_a_record_row_holding_a_tab_or_a_lines_end_is_refused(data_root):
    """A record's row is one line of tab-separated fields: a note holding a tab or a line's end is refused before the
    file is moved."""
    rel = "hunts/reproduce/r.json"
    (data_root / "hunts" / "reproduce").mkdir(parents=True)
    (data_root / rel).write_text("x")
    for note in ("a\tb", "a\nb"):
        with pytest.raises(SystemExit, match="note"):
            R.move_file(rel, "written again", note)
    assert (data_root / rel).read_text() == "x" and not (data_root / "replaced").exists()
    assert R.read_files_record(rel) == []
