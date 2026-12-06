"""Experiment `crossmodal`, task `proteomes`: a deposit's protein groups as read, the forms of an accession, the
truth by an identical translation, the lab heads compared, and the first member a route answers."""
import os

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal.proteomes import fetch as F
from idtrack_reproducibility.experiments.crossmodal.proteomes import groups as G
from idtrack_reproducibility.experiments.crossmodal.proteomes import routes as R
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ


def test_read_groups_drops_decoys_and_contaminants(tmp_path):
    p = tmp_path / "proteinGroups.txt"
    pd.DataFrame({"Protein IDs": ["A;B", "C", "D", "E"],
                  "Majority protein IDs": ["P12345-2;Q67890", "REV__X1", "CON__P02768", "sp|P11111|N_HUMAN"],
                  "Gene names": ["GENE1;GENE2", "", "ALB", ""],
                  "Fasta headers": ["", "", "", "sp|P11111|N_HUMAN GN=NAME1"],
                  "Reverse": ["", "+", "", ""], "Potential contaminant": ["", "", "+", ""]}).to_csv(p, sep="\t",
                                                                                                    index=False)
    rows = G.read_groups(str(p))
    assert rows == [("P12345-2", "GENE1", ["P12345-2", "Q67890"]), ("sp|P11111|N_HUMAN", "NAME1",
                                                                     ["sp|P11111|N_HUMAN"])]


def test_entry_reads_a_header_and_removes_the_isoform_suffix():
    assert SQ.plain("sp|P04637|P53_HUMAN") == "P04637"
    assert SQ.entry("tr|A0A024R161-3|X_HUMAN") == "A0A024R161"
    assert SQ.entry("P04637-2") == "P04637" and SQ.entry("IPI00025087.1") == "IPI00025087.1"


class _Trans:
    def __init__(self):
        self.tr = {"P1": ("G1", True, "MKV"), "P2": ("G2", False, "MKW")}
        self.by_seq = {SQ.digest("MKV"): ["P1"], SQ.digest("MKW"): ["P2"]}

    identical = SQ.Translations.identical


def test_truth_of_identical_and_off_primary(tmp_path):
    t = SQ.truth_of({"a": "mkv*", "b": "MKW", "c": ""}, _Trans(), str(tmp_path), "x")
    assert t["a"] == ("identical", frozenset({"G1"}), frozenset())
    assert t["b"][0] == "identical_off_primary" and not t["b"][1]
    assert t["c"][0] == "no_sequence"


def test_lab_key_compares_names_without_titles():
    assert F.lab_key("Prof. Dr. Matthias Mann") == F.lab_key("Matthias Mann") == "matthias mann"
    assert F.lab_key("") == ""


def test_first_member_answered():
    assert R.first(["x", "y", "z"], lambda m: frozenset({m.upper()}) if m != "x" else frozenset()) == frozenset({"Y"})
    assert R.first(["x"], lambda m: frozenset()) == frozenset()


def test_the_kept_diamond_database_is_whole_under_its_name_or_not_there(tmp_path, monkeypatch):
    """The next run reuses the database wherever it is there: a run that stops while DIAMOND makes it leaves none."""
    import subprocess

    import pytest

    def makedb(fails):
        def run(cmd, check=False, **kw):
            if cmd[1] == "makedb":
                with open(cmd[cmd.index("-d") + 1], "w") as fh:
                    fh.write("half of a database")
                if fails:
                    raise subprocess.CalledProcessError(1, cmd)
            else:  # blastp: no hit
                open(cmd[cmd.index("-o") + 1], "w").close()
        return run

    trans = _Trans()
    trans.path = str(tmp_path / "pep.fa")
    (tmp_path / "pep.fa").write_text(">P1\nMKV\n")
    monkeypatch.setattr(SQ.subprocess, "run", makedb(fails=True))
    with pytest.raises(subprocess.CalledProcessError):
        SQ.truth_of({"a": "MKVLL"}, trans, str(tmp_path / "w"), "x")
    assert os.listdir(tmp_path / "w") == []  # no database, no temporary file left
    monkeypatch.setattr(SQ.subprocess, "run", makedb(fails=False))
    SQ.truth_of({"a": "MKVLL"}, trans, str(tmp_path / "w"), "x")
    (db,) = [f for f in os.listdir(tmp_path / "w") if f.startswith("pep_")]
    assert db.endswith(".dmnd") and len(db) == len("pep_.dmnd") + 16  # whole under its name, no temporary file


def test_the_kept_diamond_files_are_named_by_the_translations_and_the_queries(tmp_path, monkeypatch):
    """A database is kept under the sha256 of the translations' file and hits under the database, the options and the
    queries: another release's translations are searched again, never by the database of the earlier ones."""
    made = []

    def run(cmd, check=False, **kw):
        made.append(cmd[1])
        if cmd[1] == "makedb":
            with open(cmd[cmd.index("-d") + 1], "w") as fh:
                fh.write(open(cmd[cmd.index("--in") + 1]).read())
        else:  # blastp: the database's one translation hit whole
            sid = open(cmd[cmd.index("-d") + 1]).read().split()[0][1:]
            with open(cmd[cmd.index("-o") + 1], "w") as fh:
                fh.write(f"a\t{sid}\t100\t5\t5\t5\t50\t1\t5\t1\t5\n")

    monkeypatch.setattr(SQ.subprocess, "run", run)
    trans = _Trans()
    trans.tr = {"P1": ("G1", True, "MKVLM"), "P2": ("G2", True, "MKVLN")}
    trans.path = str(tmp_path / "pep.fa")
    (tmp_path / "pep.fa").write_text(">P1\nMKVLM\n")
    assert SQ.truth_of({"a": "MKVLL"}, trans, str(tmp_path / "w"), "x")["a"][1] == frozenset({"G1"})
    assert SQ.truth_of({"a": "MKVLL"}, trans, str(tmp_path / "w"), "x")["a"][1] == frozenset({"G1"})
    assert made == ["makedb", "blastp"]  # the same files and question: both kept
    (tmp_path / "pep.fa").write_text(">P2\nMKVLN\n")  # another release's translations under the same name
    assert SQ.truth_of({"a": "MKVLL"}, trans, str(tmp_path / "w"), "x")["a"][1] == frozenset({"G2"})
    assert made == ["makedb", "blastp", "makedb", "blastp"]
