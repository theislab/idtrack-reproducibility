"""Data manifests: one row per file with its source and rebuild, and the check against the data root."""
import os

from idtrack_reproducibility import manifests as MAN


def setup(tmp_path, data_root):
    repo = tmp_path / "repo"
    (repo / "manifests").mkdir(parents=True)
    (repo / "manifests" / "areas.toml").write_text(
        '[[area]]\nname = "truth"\nfolders = ["truth"]\nexclude = [\'\\.tmp$\']\nrebuild = "fetch"\n'
        "rules = [['/rest/', \"none: a service's answer of a date\"]]\n")
    t = data_root / "truth" / "sus_scrofa"
    (t / "gtf").mkdir(parents=True)
    (t / "rest").mkdir()
    (t / "gtf" / "genes_3.tsv.gz").write_bytes(b"abc")
    (t / "rest" / "archive.json").write_text("{}")
    (t / "gtf" / "x.tmp").write_text("scratch")
    (t / "SOURCES.tsv").write_text("what\turl\tbytes\tmd5\tfetched\ngtf/3\thttps://example.org/g.gtf.gz\t3\tm\t2026-11-11T00:00:00\n")
    return str(repo), t


def test_build_lists_every_file_with_source_and_rebuild(tmp_path, data_root):
    repo, t = setup(tmp_path, data_root)
    area = MAN.areas(repo)[0]
    rows = {r["path"]: r for r in MAN.build(repo, "truth", area)}
    assert set(rows) == {"truth/sus_scrofa/gtf/genes_3.tsv.gz", "truth/sus_scrofa/rest/archive.json",
                         "truth/sus_scrofa/SOURCES.tsv"}
    g = rows["truth/sus_scrofa/gtf/genes_3.tsv.gz"]
    assert g["source"] == "https://example.org/g.gtf.gz" and g["time"] == "2026-11-11T00:00:00" and g["bytes"] == 3
    assert rows["truth/sus_scrofa/rest/archive.json"]["rebuild"].startswith("none:")
    assert os.path.exists(os.path.join(repo, "manifests", "truth.tsv"))


def test_check_finds_changed_and_missing_files(tmp_path, data_root):
    repo, t = setup(tmp_path, data_root)
    MAN.build(repo, "truth", MAN.areas(repo)[0])
    problems, skipped = [], []
    MAN.check(repo, problems, skipped)
    assert problems == []
    (t / "gtf" / "genes_3.tsv.gz").write_bytes(b"abd")  # same size, other content
    os.remove(t / "rest" / "archive.json")
    MAN.check(repo, problems, skipped)
    assert sorted(p[2].split(":")[0] for p in problems) == ["missing in the data root", "sha256 differs"]


# The truth store seeded from a mirror by the committed manifest (`harness/seed_truth.py`), on made folders.

def _manifest_of(truth):
    """The manifest's rows of a made truth folder (as `manifest truth` writes them: path, bytes, sha256)."""
    rows = []
    for dp, _, fns in os.walk(truth):
        for f in sorted(fns):
            p = os.path.join(dp, f)
            rows.append(dict(path="truth/" + os.path.relpath(p, truth), bytes=str(os.path.getsize(p)),
                             sha256=MAN.sha256(p)))
    return rows


def _tree(folder):
    return {os.path.relpath(os.path.join(dp, f), folder): open(os.path.join(dp, f), "rb").read()
            for dp, _, fns in os.walk(folder) for f in fns}


HEAD = "what\turl\tbytes\tmd5\tfetched\n"


def _store_and_mirror(data_root, tmp_path):
    """A store, and a mirror made from a copy of it by later fetches: new files with their rows appended."""
    import shutil
    store = data_root / "truth"
    (store / "sus_scrofa" / "gtf").mkdir(parents=True)
    (store / "sus_scrofa" / "gtf" / "genes_3.tsv.gz").write_bytes(b"g3")
    (store / "sus_scrofa" / "SOURCES.tsv").write_text(HEAD + "gtf/3\thttps://example.org/3\t2\tm3\tt3\n")
    (store / "sus_scrofa" / "mirbase").mkdir()
    (store / "sus_scrofa" / "mirbase" / "_unavailable.tsv").write_text("https://example.org/a\t404\tt1\n")
    mirror = tmp_path / "rehearsal" / "truth"
    shutil.copytree(store, mirror)
    (mirror / "sus_scrofa" / "gtf" / "genes_4.tsv.gz").write_bytes(b"g4")
    (mirror / "sus_scrofa" / "gtf" / "tx_4.tsv.gz").write_bytes(b"t4")
    with open(mirror / "sus_scrofa" / "SOURCES.tsv", "a") as fh:
        fh.write("gtf/4\thttps://example.org/4\t2\tm4\tt4\n")
    with open(mirror / "sus_scrofa" / "mirbase" / "_unavailable.tsv", "a") as fh:
        fh.write("https://example.org/b\t404\tt2\n")
    (mirror / "oryctolagus_cuniculus" / "core").mkdir(parents=True)  # an organism the store has not
    (mirror / "oryctolagus_cuniculus" / "core" / "meta.txt.gz").write_bytes(b"m")
    (mirror / "oryctolagus_cuniculus" / "SOURCES.tsv").write_text(HEAD + "core/meta\thttps://example.org/m\t1\tm\tt\n")
    return store, mirror


def test_the_truth_is_seeded_from_a_mirror_by_its_manifest(tmp_path, data_root):
    from idtrack_reproducibility.harness import seed_truth as ST
    store, mirror = _store_and_mirror(data_root, tmp_path)
    rows = _manifest_of(str(mirror))
    before = _tree(str(store))
    counts, problems = ST.seed(str(mirror), dry=True, rows=rows, out=lambda s: None)
    assert _tree(str(store)) == before and problems == []  # dry: nothing written
    assert counts["taken"] == 3 and counts["lines added"] == 4
    counts, problems = ST.seed(str(mirror), rows=rows, out=lambda s: None)
    assert problems == [] and counts["taken"] == 3 and counts["held"] == 1 and counts["lines added"] == 4
    assert _tree(str(store)) == _tree(str(mirror))  # byte for byte what the manifest describes
    again, problems = ST.seed(str(mirror), rows=rows, out=lambda s: None)  # nothing twice
    assert problems == [] and again["taken"] == 0 and again["lines added"] == 0 and again["held"] == 4
    assert _tree(str(store)) == _tree(str(mirror))


def test_the_truth_seed_takes_no_file_of_other_bytes_and_overwrites_nothing(tmp_path, data_root):
    from idtrack_reproducibility.harness import seed_truth as ST
    store, mirror = _store_and_mirror(data_root, tmp_path)
    rows = _manifest_of(str(mirror))
    (mirror / "sus_scrofa" / "gtf" / "tx_4.tsv.gz").write_bytes(b"other")  # not the manifest's bytes
    (store / "sus_scrofa" / "gtf" / "genes_3.tsv.gz").write_bytes(b"mine")  # the store's own file
    with open(store / "sus_scrofa" / "SOURCES.tsv", "a") as fh:
        fh.write("gtf/9\thttps://example.org/9\t2\tm9\tt9\n")  # a row the store gained since the copy
    sources = (store / "sus_scrofa" / "SOURCES.tsv").read_text()
    out = []
    counts, problems = ST.seed(str(mirror), rows=rows, out=out.append)
    assert counts["differs"] == 1 and counts["other bytes in the store"] == 1 and counts["table held back"] == 1
    assert not (store / "sus_scrofa" / "gtf" / "tx_4.tsv.gz").exists()
    assert (store / "sus_scrofa" / "gtf" / "genes_4.tsv.gz").read_bytes() == b"g4"
    assert (store / "sus_scrofa" / "gtf" / "genes_3.tsv.gz").read_bytes() == b"mine"  # never written over
    # the organism's rows wait for the file not taken; a table whose folder is whole gets its rows
    assert (store / "sus_scrofa" / "SOURCES.tsv").read_text() == sources
    assert (store / "sus_scrofa" / "mirbase" / "_unavailable.tsv").read_text().endswith("b\t404\tt2\n")
    assert (store / "oryctolagus_cuniculus" / "SOURCES.tsv").read_text() == \
        (mirror / "oryctolagus_cuniculus" / "SOURCES.tsv").read_text()
    assert any("tx_4.tsv.gz" in p and "sha256" in p for p in problems) and len(problems) == 3
    assert not [f for f in _tree(str(store)) if f.endswith(".tmp")]
    # with the mirror's file right, the rows join the store's own, which keeps its later row
    (mirror / "sus_scrofa" / "gtf" / "tx_4.tsv.gz").write_bytes(b"t4")
    counts, problems = ST.seed(str(mirror), rows=rows, out=out.append)
    assert counts["taken"] == 1 and counts["lines added"] == 1 and len(problems) == 1  # the store's own genes_3
    got = (store / "sus_scrofa" / "SOURCES.tsv").read_text()
    assert got == sources + "gtf/4\thttps://example.org/4\t2\tm4\tt4\n"


def test_merge_rows_adds_each_row_once():
    from idtrack_reproducibility.harness import seed_truth as ST
    assert ST.merge_rows("h\na\nb\n", "h\na\nb\nc\nd\n") == ["c", "d"]
    assert ST.merge_rows("h\na\n", "h\na\na\n") == ["a"]  # a row twice in the mirror is two rows
    assert ST.merge_rows("h\nx\n", "h\na\n") == ["a"]
    assert ST.merge_rows("", "h\na\n") == ["h", "a"]


def test_the_truth_seed_reads_the_manifest_that_manifest_truth_writes(tmp_path, data_root, monkeypatch):
    """The manifest made from the rehearsal's data root (`idtrack-repro manifest truth` there), committed, seeds the
    store of record."""
    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.harness import seed_truth as ST
    store, mirror = _store_and_mirror(data_root, tmp_path)
    repo, _ = setup(tmp_path, tmp_path / "unused")
    monkeypatch.setenv("IDTRACK_REPRO_DATA_ROOT", str(mirror.parent))
    CFG.reset()
    MAN.build(repo, "truth", MAN.areas(repo)[0])
    monkeypatch.setenv("IDTRACK_REPRO_DATA_ROOT", str(data_root))
    CFG.reset()
    rows = ST.manifest_rows(repo)
    assert {r["path"] for r in rows} == {"truth/" + p for p in _tree(str(mirror))}
    counts, problems = ST.seed(str(mirror), rows=rows, out=lambda s: None)
    assert problems == [] and _tree(str(store)) == _tree(str(mirror))
