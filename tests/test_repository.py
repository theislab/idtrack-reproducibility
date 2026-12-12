"""The configuration, the job runner's local mode and the checks' patterns."""
import os
import re

import pytest

from idtrack_reproducibility import check as CHK
from idtrack_reproducibility import config as CFG
from idtrack_reproducibility import jobs


def test_defaults_without_a_file(data_root):
    c = CFG.get()
    assert c.truth == os.path.join(str(data_root), "truth")
    assert c.families == os.path.join(str(data_root), "families")
    assert c.runner == "local"


def test_file_paths_are_read_from_the_files_folder(tmp_path, monkeypatch):
    for k in list(os.environ):
        if k.startswith("IDTRACK_REPRO_"):
            monkeypatch.delenv(k)
    cfg = tmp_path / "conf" / "idtrack-repro.toml"
    cfg.parent.mkdir()
    cfg.write_text('[data]\nroot = "../store"\ntruth = "/elsewhere/truth"\n[trees.t1]\ncommit = "abc"\nsource = "tree"\n'
                   '[trees.t1.graphs]\nsus_scrofa = "g/pig.npz"\n[jobs]\nrunner = "slurm"\n[jobs.slurm]\nqos = "q1"\n')
    monkeypatch.setenv("IDTRACK_REPRO_CONFIG", str(cfg))
    monkeypatch.setenv("IDTRACK_REPRO_SLURM_QOS", "q2")
    CFG.reset()
    c = CFG.get()
    assert c.root == str(tmp_path / "store")
    assert c.harness == str(tmp_path / "store" / "harness")
    assert c.truth == "/elsewhere/truth"
    assert c.tree("t1")["source"] == str(tmp_path / "conf" / "tree")
    assert c.graph("t1", "sus_scrofa") == str(tmp_path / "conf" / "g" / "pig.npz")
    assert c.slurm["qos"] == "q2"  # the variable wins over the file
    with pytest.raises(SystemExit):
        c.tree("t2")
    CFG.reset()


def test_local_runner_runs_the_command_and_keeps_its_log(data_root, tmp_path):
    jid = jobs.submit("hello", "echo hello-$PYTHONHASHSEED", str(tmp_path / "logs"))
    assert jid.startswith("local:")
    logs = os.listdir(tmp_path / "logs")
    assert len(logs) == 1 and open(tmp_path / "logs" / logs[0]).read().strip() == "hello-0"
    with pytest.raises(SystemExit):
        jobs.submit("fails", "exit 3", str(tmp_path / "logs"))


# the examples are written in pieces, so that this file does not hold the text it tests
@pytest.mark.parametrize("text,flagged", [
    ("data in /" + "home/someone/work", "machine path"),
    ("see /" + "lustre/groups/x", "machine path"),
    ("written by an AI " + "ag" + "ent working on it", "production mention"),
    ("as deci" + "sion 71 says", "private decision number"),
    ("finding accuracy" + "_build-4", "private review finding"),
    ("built in S" + "2b", "private plan stage"),
    ("rule `support_ranks_shared_name`; hunt finding IN-3; the data root's truth/", None),
])
def test_forbidden_text(text, flagged):
    hits = [n for n, p in CHK.FORBIDDEN if re.search(p, text)]
    assert hits == ([flagged] if flagged else [])


def test_anchors_follow_github(tmp_path):
    p = tmp_path / "x.md"
    p.write_text("# The accuracy harness\n## The corrections of the judge\n## `score.py` and A*: runs\n## Same\n## Same\n"
                 "```\n# not a heading\n```\n")
    a = CHK.anchors_of(str(p))
    assert {"the-accuracy-harness", "the-corrections-of-the-judge", "scorepy-and-a-runs", "same", "same-1"} <= a
    assert "not-a-heading" not in a


def test_no_tracked_file_shows_a_machine_path_the_account_or_a_work_order_name():
    """Code, docs, configurations, results and manifests (their compressed ones too) name no path of a machine, no
    account and no agent or work order: the cluster's paths live only in the data root's own configuration."""
    from idtrack_reproducibility import check as K
    problems = []
    K.check_text(K.tracked_files(), problems)
    bad = [p for p in problems if p[2].split(":")[0] in ("machine path", "cluster account or work folder",
                                                           "agent or work-order name", "production mention")]
    assert not bad, bad[:5]
    for name, text in (("machine path", "/" + "home/someone/x"), ("machine path", "/" + "lustre/groups/x"),
                       ("cluster account or work folder", "idtrack_upgrade_" + "work"),
                       ("agent or work-order name", "cleanup_" + "repro")):
        assert any(n == name and __import__("re").search(p, text) for n, p in K.FORBIDDEN), (name, text)


def test_no_tracked_file_names_an_unpublished_input():
    """Code, docs, configurations, results and manifests name nothing the repository does not publish: neither the
    unpublished inputs' project nor any of their datasets' keys (held by their sha256 only)."""
    from idtrack_reproducibility import check as K
    problems = []
    K.check_text(K.tracked_files(), problems)
    bad = [p for p in problems if p[2].startswith("a name the repository does not publish")]
    assert not bad, bad[:5]


def test_an_unpublished_name_is_found_by_its_checksum(monkeypatch):
    import hashlib
    from idtrack_reproducibility import check as K
    names = ("zorblat", "quux project", "smith2020_example")
    monkeypatch.setattr(K, "UNPUBLISHED", {hashlib.sha256(n.encode()).hexdigest()[:16] for n in names})
    K._unpublished.cache_clear()
    assert K.unpublished_name("read from the Zorblat checkout") == "zorblat"  # a word, in any case
    assert K.unpublished_name("the Quux project's matrices") == "quux project"  # two adjacent words
    assert K.unpublished_name("copied into inputs/quux-project/") == "quux project"
    assert K.unpublished_name("d2m|smith2020_example|3|all") == "smith2020_example"  # a dataset key
    assert K.unpublished_name("results/smith2020_example_human.tsv") == "smith2020_example"  # its prefix
    assert K.unpublished_name("a quux; the project; zorblatt; jones2021_example") is None
    K._unpublished.cache_clear()


def test_generic_words_are_no_unpublished_name():
    from idtrack_reproducibility import check as K
    assert K.unpublished_name("a reference atlas; the Human Cell Atlas; an atlas builder's first task; GSM5387818") is None


def test_a_fetched_files_name_is_read_for_machine_traces_only(tmp_path, monkeypatch):
    """A manifest of fetched files holds the names its sources gave: a sample named by a letter, a dash and a number,
    or by a word the repository does not publish, is no finding, but a machine path in any column is still found."""
    import hashlib
    sample, decided = "C" + "-2", "decision" + " 7"
    from idtrack_reproducibility import check as K
    monkeypatch.setattr(K, "UNPUBLISHED", {hashlib.sha256(b"zorblat").hexdigest()[:16]})
    K._unpublished.cache_clear()
    d = tmp_path / "experiments" / "x"
    d.mkdir(parents=True)
    (d / "fetched.tsv").write_text("path\turl\tsource\n"
                                   f"GSM1/GSM1_{sample}.tsv\thttps://host/GSM1_{sample}.tsv\ta file\n"
                                   f"GSM2/a.tsv\thttps://host/a.tsv\tread in {decided}\n"
                                   "GSM3/b.tsv\t/" + "home/someone/b.tsv\ta file\n"
                                   "GSM4/WT-Zorblat.tsv\thttps://host/WT-Zorblat.tsv\ta file\n"
                                   "GSM5/c.tsv\thttps://host/c.tsv\ta Zorblat file\n")
    monkeypatch.setattr(K, "ROOT", str(tmp_path))
    problems = []
    K.check_text(["experiments/x/fetched.tsv"], problems)
    K._unpublished.cache_clear()
    assert [(p[1], p[2].split(":")[0].split(" (")[0]) for p in problems] == [
        ("experiments/x/fetched.tsv:3", "private decision number"), ("experiments/x/fetched.tsv:4", "machine path"),
        ("experiments/x/fetched.tsv:6", "a name the repository does not publish")]


def test_the_limitations_the_experiments_measure_name_their_tables():
    """Each limitation measured by an experiment names a table its experiment's document describes; a partly measured
    one says what is not covered; one measured nowhere is stated or leaves with its reason; methods.md shows them."""
    import csv
    from idtrack_reproducibility import check as K
    p = os.path.join(K.ROOT, "src", "idtrack_reproducibility", "families", "limitations_experiments.tsv")
    rows = list(csv.DictReader(open(p, newline=""), delimiter="\t", quoting=csv.QUOTE_NONE))
    methods = open(os.path.join(K.ROOT, "docs", "methods.md")).read()
    assert rows and len({r["limitation"] for r in rows}) == len(rows)
    for r in rows:
        assert r["coverage"] in ("full", "partly", "stated", "left"), r
        if r["coverage"] in ("full", "partly"):
            doc = open(os.path.join(K.ROOT, "docs", "experiments", f"{r['experiment']}.md")).read()
            assert r["table"].split("<")[0] in doc and r["holds"], r
        assert bool(r["note"]) == (r["coverage"] != "full"), r
        assert (f"`{r['limitation']}`" in methods) == (r["coverage"] != "left"), r


def test_a_result_file_name_keeps_a_source_s_spelling_and_no_two_names_differ_in_case_only(tmp_path, monkeypatch):
    """A result file's name may carry upper case where it is taken from a source (an accession, a collection's
    version); a name with another character, and two names of one folder that differ in case only, are problems."""
    from idtrack_reproducibility import check as K
    folder = tmp_path / "results" / "experiments" / "demo"
    folder.mkdir(parents=True)
    for name in ("instance_GSE139249.json", "red_rows_msigdb_2026.2.Hs.tsv", "a b.tsv", "case.tsv", "CASE.tsv"):
        (folder / name).write_text("x\n")
    monkeypatch.setattr(K, "ROOT", str(tmp_path))
    problems = []
    K.check_results(problems, [])
    style = sorted((p[1], p[2].split(":")[0]) for p in problems if p[0] == "style")
    assert style == [("results/experiments/demo/CASE.tsv", "names of one folder that differ in case only"),
                     ("results/experiments/demo/a b.tsv", "result file name must match "
                      + K.NAME_RULES["result file"])]
