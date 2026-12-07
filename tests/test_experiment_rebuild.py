"""The rebuild experiment on invented gene models: each rule's links, the record's second tier, the fold, the lift."""
import hashlib

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.rebuild import lift as LF
from idtrack_reproducibility.experiments.rebuild import record as RC
from idtrack_reproducibility.experiments.rebuild import rules as RU
from idtrack_reproducibility.experiments.rebuild import fetch as FE

THR = dict(one_to_one=0.5, containment=0.5, exon=0.9, transcript=0.25, min_aligned=0.5)


def gene(gid, start, end, *chains, seq="1", strand="+", biotype="protein_coding"):
    g = RU.Gene(gid, seq, strand, start, end, biotype)
    for i, c in enumerate(chains):
        g.transcripts[f"{gid}T{i}"] = tuple(c)
    return g


def test_footprint_and_shared():
    g = gene("G", 100, 400, [(100, 200), (300, 400)], [(150, 250)])
    assert g.footprint() == [(100, 250), (300, 400)]
    assert RU.bases(g.footprint()) == 151 + 101
    assert RU.shared([(1, 10), (20, 30)], [(5, 25)]) == 6 + 6


def test_identical_coordinates_and_transcripts():
    old = RU.Index({"X": gene("X", 100, 400, [(100, 200), (300, 400)]), "P": gene("P", 1000, 2000, [(1000, 2000)])})
    new = RU.Index({"Y": gene("Y", 100, 400, [(100, 200), (300, 400)]), "P": gene("P", 1000, 2000, [(1000, 2000)])})
    links, _ = RU.propose("X", old, new, THR, born={"Y"})
    for rule in ("a_coordinates", "b_transcript_set", "b_one_transcript", "c_overlap_1to1", "d_overlap_nm",
                 "e_ensembl_published", "span", "portal"):
        assert set(links[rule]) == {"Y"}, rule
    assert links["b_transcript_ids"] == {}  # the transcript ids differ (XT0 against YT0)
    assert RU.cascade(links)[0] == "a_coordinates"


def test_merge_into_a_present_gene_is_not_one_to_one():
    # X's exons lie inside P, which lives on: (c) refuses (P's best partner is P itself), (d) links
    old = RU.Index({"X": gene("X", 150, 180, [(150, 180)]), "P": gene("P", 100, 400, [(100, 200), (300, 400)])})
    new = RU.Index({"P": gene("P", 100, 400, [(100, 200), (300, 400)])})
    links, table = RU.propose("X", old, new, THR, born=set())
    assert links["c_overlap_1to1"] == {}
    assert set(links["d_overlap_nm"]) == {"P"}
    assert table["P"][1] == 1.0
    assert links["portal"] == {}


def test_split_links_both_halves_under_d_only():
    old = RU.Index({"X": gene("X", 100, 400, [(100, 200), (300, 400)])})
    new = RU.Index({"Y1": gene("Y1", 100, 200, [(100, 200)]), "Y2": gene("Y2", 300, 400, [(300, 400)])})
    links, _ = RU.propose("X", old, new, THR, born={"Y1", "Y2"})
    assert set(links["d_overlap_nm"]) == {"Y1", "Y2"}
    assert links["c_overlap_1to1"] == {}  # a tie of shared bases: no single best partner
    assert links["a_coordinates"] == {}


def test_other_strand_is_never_linked():
    old = RU.Index({"X": gene("X", 100, 400, [(100, 400)])})
    new = RU.Index({"Y": gene("Y", 100, 400, [(100, 400)], strand="-")})
    links, _ = RU.propose("X", old, new, THR, born={"Y"})
    assert all(not v for v in links.values())


def test_control_links_self():
    old = RU.Index({"X": gene("X", 100, 400, [(100, 400)])})
    new = RU.Index({"X": gene("X", 100, 400, [(100, 400)])})
    links, _ = RU.propose("X", old, new, THR, born=set(), exclude_self=False)
    assert set(links["c_overlap_1to1"]) == {"X"}
    links, _ = RU.propose("X", old, new, THR, born=set())
    assert links["c_overlap_1to1"] == {}


def test_ensembl_published_match():
    assert RU.ensembl_match([(100, 199), (300, 399)], [(100, 199), (500, 599)], 0.9, 0.25)  # 1 of 3 exons
    assert not RU.ensembl_match([(100, 199)], [(150, 249)], 0.9, 0.25)  # half of the longer exon


def test_tier2_through_transcripts_and_translations():
    tx_old = {"X": [("T1", "P1"), ("T2", "")], "Z": [("T9", "P9")]}
    gene_of_new = {"T1": "Y", "T5": "W", "P9b": "V"}
    out = RC.tier2(["X", "Z"], tx_old, None, {"T2": {"T5"}}, {"P9": {"P9b"}}, gene_of_new)
    assert out == {"X": {"Y", "W"}, "Z": {"V"}}


def test_units_and_fold():
    import pandas as pd

    ev = pd.DataFrame(dict(old_id=["B", "C", None, "E"], new_id=["A", "B", "D", None], session=[1, 1, 2, 2]))
    sessions = {1: dict(new_release="100"), 2: dict(new_release="101")}
    u = RC.units(ev, sessions, [("B", "A"), ("C", "B"), (None, "D"), ("E", None)])  # drawn on the same events
    assert u["C"] == u["B"] == u["A"] == "A" and u["D"] == "D" and u["E"] == "E"
    want = "sealed" if int(hashlib.sha256(b"idtrack-fold-2026-11-30:A").hexdigest()[:8], 16) % 2 else "open"
    assert FO.fold("A") == want


class _Chain:
    def __init__(self, blocks):
        self.index = {}
        for tname, bl in blocks.items():
            bl.sort()
            m, maxend = -1, []
            for b in bl:
                m = max(m, b[1])
                maxend.append(m)
            self.index[tname] = (bl, maxend)


def test_lift_maps_and_refuses():
    # one block: 0-based [0, 1000) of "1" -> [5000, 6000) of "1" on the forward strand
    ch = _Chain({"1": [(0, 1000, "1", "+", 10000, 5000)]})
    m, share = LF.map_gene(ch, gene("X", 101, 300, [(101, 200), (251, 300)]), 0.5)
    assert share == 1.0 and m.transcripts["XT0"] == ((5101, 5200), (5251, 5300)) and m.start == 5101
    m, why = LF.map_gene(ch, gene("X", 101, 300, [(101, 200)], seq="2"), 0.5)
    assert m is None and "not in the chain" in why
    m, why = LF.map_gene(ch, gene("X", 901, 1300, [(901, 1300)]), 0.5)  # a quarter aligned
    assert m is None


def test_releases_after_the_target_are_held_out():
    import pytest

    from idtrack_reproducibility.target import TARGET

    assert FE.releases("110-112,114") == [110, 111, 112, 114]
    assert FE.releases(f"{TARGET - 1}-{TARGET}") == [TARGET - 1, TARGET]
    with pytest.raises(SystemExit):
        FE.releases(f"{TARGET}-{TARGET + 1}")
    assert FE.choose(["Homo_sapiens.GRCh38.110.gtf.gz", "Homo_sapiens.GRCh38.110.chr_patch_hapl_scaff.gtf.gz",
                      "Homo_sapiens.GRCh38.110.chr.gtf.gz", "Homo_sapiens.GRCh38.110.abinitio.gtf.gz"],
                     "homo_sapiens", 110) == ("Homo_sapiens.GRCh38.110.chr_patch_hapl_scaff.gtf.gz", "chr_patch_hapl_scaff")
    assert FE.choose(["Homo_sapiens.GRCh38.80.gtf.gz", "Homo_sapiens.GRCh38.80.chr.gtf.gz"], "homo_sapiens", 80) == (
        "Homo_sapiens.GRCh38.80.gtf.gz", "main")


def test_outcome_classes():
    from idtrack_reproducibility.experiments.rebuild import score as SC

    assert SC.outcome({"A"}, {"A"}, set()) == "same"
    assert SC.outcome({"A", "B"}, {"A"}, set()) == "part"
    assert SC.outcome({"B"}, {"A"}, set()) == "other"
    assert SC.outcome(set(), {"A"}, set()) == "missed"
    assert SC.outcome({"B"}, set(), set()) == "hole"
    assert SC.outcome(set(), set(), set()) == "none"
    assert SC.outcome({"B"}, set(), {"B"}) == "same"  # the second tier is the reference where the first is empty


def test_link_verdicts():
    import pandas as pd

    from idtrack_reproducibility.experiments.rebuild import score as SC

    q = pd.DataFrame(dict(session=[1, 1, 1], gene_id=["X", "Z", "W"], tier1=["A", "", ""], tier2=["A;B", "C", ""]))
    links = pd.DataFrame(dict(session=[1, 1, 1, 1, 1], gene_id=["X", "X", "X", "Z", "W"], linked=["A", "B", "D", "C", "E"]))
    v = SC.verdicts(q, links)["verdict"].tolist()
    assert v == ["tier1", "tier2", "elsewhere", "tier2", "silent"]
    v1 = SC.verdicts(q, links, only_tier1=True)["verdict"].tolist()
    assert v1 == ["tier1", "elsewhere", "elsewhere", "silent", "silent"]


def test_sequence_verdict():
    from idtrack_reproducibility.experiments.rebuild import judge as JU

    row = dict(**{"class": "one"}, named="Y", hits="Y:900;Z:300;V:10", aligned_bases="1000", copy_genes="")
    assert JU.verdict(row, "Y", 1000) == "same"
    assert JU.verdict(row, "Z", 5000) == "part"  # 30 % of the aligned bases
    assert JU.verdict(row, "V", 1000) == "touch"
    assert JU.verdict(row, "Q", 1000) == "elsewhere"
    assert JU.verdict(None, "Y", 1000) == "not_judged"
    assert JU.verdict(dict(**{"class": "unaligned"}), "Y", 1000) == "unaligned"


def _rebuild_tables():
    """Invented step tables: two open lineages, two sealed and the seen one (sealed, left out), one retired id each."""
    import pandas as pd

    opens = [f"ENSG{i:011d}" for i in range(300) if FO.fold(f"ENSG{i:011d}") == "open"][:2]
    seals = [f"ENSG{i:011d}" for i in range(300) if FO.fold(f"ENSG{i:011d}") == "sealed"][:2]
    seen = sorted(FO.seen("rebuild"))[0]
    units = opens + seals + [seen]
    q = pd.DataFrame(dict(session=[1, 1, 2, 2, 2], old_release=[90, 90, 91, 91, 91], new_release=[91, 91, 92, 92, 92],
                          assembly_change=False, gene_id=[f"X{i}" for i in range(5)], biotype="protein_coding",
                          seq_kind="chromosome", unit=units, fold=[FO.fold(u) for u in units],
                          tier1=["Y0", "", "Y2", "Y3", "Y4"], tier2="", mapped="", cascade="c_overlap_1to1"))
    links = pd.DataFrame(dict(rule="c_overlap_1to1", session=[1, 2, 2, 2], gene_id=["X0", "X2", "X3", "X4"],
                              linked=["Y0", "Y2", "Z", "Y4"], detail=""))
    ev = pd.DataFrame(dict(session=[1, 2, 2, 2], old_id=["X0", "X2", "X3", "X4"], new_id=["Y0", "Y2", "Y3", "Y4"],
                           score=1.0, old_retired=True, new_in_gtf=True, kind="1:1", old_biotype="protein_coding",
                           unit=[units[0], units[2], units[3], units[4]],
                           fold=[FO.fold(u) for u in (units[0], units[2], units[3], units[4])]))
    info = pd.DataFrame(dict(session=[1, 2], status="rebuilt", old_release=[90, 91], new_release=[91, 92],
                             assembly_change=False))
    return dict(questions=q, links=links, events=ev, control=pd.DataFrame(), info=info)


def test_the_rules_are_scored_for_three_halves_without_the_seen(tmp_path, monkeypatch):
    import pandas as pd

    from idtrack_reproducibility.experiments.rebuild import score as SC
    from idtrack_reproducibility.experiments.rebuild import step as STP

    monkeypatch.setattr(SC, "load", lambda organism: _rebuild_tables())
    monkeypatch.setattr(STP, "products", lambda organism: str(tmp_path))
    monkeypatch.setattr(SC, "_place", lambda org, rel, gid, cache: gid)
    SC.run("homo_sapiens")
    o = pd.read_csv(tmp_path / "scores" / "outcomes.tsv", sep="\t")
    c = o[(o.rule == "c_overlap_1to1") & (o.stratum == "primary_within")].set_index("fold")
    assert c["questions"].tolist() == [2, 2, 4] and c["same"].tolist() == [1, 1, 2] and c["other"].tolist() == [0, 1, 1]
    assert c["judged_units"].tolist() == [2, 2, 4] and c["seen_left_out"].tolist() == [0, 1, 1]
    r = pd.read_csv(tmp_path / "scores" / "rules.tsv", sep="\t")
    assert set(r.fold) == {"open", "sealed", "both"}
    b = pd.read_csv(tmp_path / "scores" / "by_step.tsv", sep="\t")
    assert b.groupby("fold")["retired"].sum().to_dict() == {"both": 4, "open": 2, "sealed": 2}


def test_compare_and_judge_write_three_halves_and_publish_no_held_out_row_of_idtrack(tmp_path):
    import pandas as pd

    from idtrack_reproducibility.experiments.rebuild import compare as CP
    from idtrack_reproducibility.experiments.rebuild import judge as JG

    q = _rebuild_tables()["questions"]
    df = pd.DataFrame([dict(unit=u, fold=f, target="step", stratum="primary_within", tier="none", rule=r,
                            cls="same" if i % 2 else "differ") for i, (u, f) in enumerate(zip(q.unit, q.fold))
                       for r in ("cascade", "portal")])
    s = CP.summary(df, "homo_sapiens")
    c = s[s.rule == "cascade"].set_index("fold")
    assert c["judged_units"].tolist() == [2, 2, 4] and c["seen_left_out"].tolist() == [0, 1, 1]
    links = pd.DataFrame([dict(unit=u, fold=f, seq_kind="chromosome", assembly_change=False, tier="tier1", route=r,
                               verdict="same", judged_at_step=True) for u, f in zip(q.unit, q.fold)
                          for r in ("cascade", "idtrack")])
    rates = JG.rates(links)
    i = rates[rates.route == "idtrack"].set_index("fold")
    assert i["judged"].tolist() == [2, 2, 4] and i["seen_left_out"].tolist() == [0, 1, 1]
    JG.write_halves(rates, str(tmp_path / "judged_rates.tsv"), "homo_sapiens")
    pub = pd.read_csv(tmp_path / "judged_rates.tsv", sep="\t")
    twin = pd.read_csv(tmp_path / "judged_rates_sealed.tsv", sep="\t")
    assert set(pub[pub.route == "idtrack"].fold) == {"open"} and set(pub[pub.route == "cascade"].fold) == {
        "open", "sealed", "both"}
    assert set(twin.fold) == {"sealed", "both"} and set(twin.route) == {"idtrack", "cascade"}
    assert set(JG.summary(links).fold) == {"open", "sealed", "both"}


def test_a_judged_share_interval_resamples_the_lineages_with_all_their_links(monkeypatch):
    """Links of one lineage unit are drawn together: `boot`, the bootstrap over the lineage units, is wider than
    Wilson's over the links where a unit holds several judged links of a cell; `wilson` beside it is Wilson's over the
    links in every cell; one seed gives one frame."""
    import pandas as pd

    from idtrack_reproducibility.experiments.rebuild import judge as JG

    monkeypatch.setattr(FO, "seen", lambda e: frozenset())

    def links(units, per):
        return pd.DataFrame([dict(unit=f"U{u}", fold=FO.fold(f"U{u}"), seq_kind="chromosome", assembly_change=False,
                                  tier="tier1", route="cascade", verdict="same" if u % 2 == 0 else "elsewhere")
                             for u in range(units) for _ in range(per)])

    def both(rates):
        return rates[rates["fold"] == "both"].iloc[0]

    def ends(text):
        return tuple(float(x) for x in text.strip("()").split(","))

    r = JG.rates(links(20, 3))
    b = both(r)
    assert (b["links"], b["judged"], b["right"], b["judged_units"]) == (60, 60, 30, 20)
    assert b["wilson"] == JG.wilson(30, 60)
    lo, hi = ends(JG.wilson(30, 60))
    assert ends(b["boot"])[0] < lo and ends(b["boot"])[1] > hi
    pd.testing.assert_frame_equal(r, JG.rates(links(20, 3)))
    one = JG.rates(links(60, 1))
    assert all(w == JG.wilson(int(k), int(n)) for w, k, n in zip(one["wilson"], one["right"], one["judged"]))
    assert both(one)["boot"] != ""


def test_a_class_or_cell_of_the_sealed_half_alone_changes_no_published_byte(tmp_path):
    """IDTrack's answers on the sealed units alone vary (a class, a verdict, a cell seen only there): the published
    summaries are the same bytes, their class columns every class as integers, and no open row of a sealed cell."""
    import pandas as pd

    from idtrack_reproducibility.experiments import sealed_twin as SV
    from idtrack_reproducibility.experiments.rebuild import compare as CP
    from idtrack_reproducibility.experiments.rebuild import judge as JG

    q = _rebuild_tables()["questions"]

    def tsv(t, p):
        t.to_csv(p, sep="\t", index=False)

    def published(sealed_cls, sealed_verdict, sealed_tier, name):
        cmp_rows = [dict(unit=u, fold=f, target="step", stratum="primary_within", tier="none", rule="cascade",
                         cls=("same" if f == "open" else sealed_cls)) for u, f in zip(q.unit, q.fold)]
        links = [dict(unit=u, fold=f, seq_kind="chromosome", assembly_change=False, route="idtrack",
                      tier="tier1" if f == "open" else sealed_tier, judged_at_step=True,
                      verdict="same" if f == "open" else sealed_verdict) for u, f in zip(q.unit, q.fold)]
        links = pd.DataFrame(links)
        out = tmp_path / name
        out.mkdir()
        SV.write_pair(CP.summary(pd.DataFrame(cmp_rows), "homo_sapiens"), str(out / "c.tsv"), True, tsv,
                      organism="homo_sapiens")
        JG.write_halves(JG.summary(links), str(out / "s.tsv"), "homo_sapiens")
        JG.write_halves(JG.rates(links), str(out / "r.tsv"), "homo_sapiens")
        return {f: (out / f).read_bytes() for f in ("c.tsv", "s.tsv", "r.tsv")}

    a = published("same", "same", "tier1", "a")
    b = published("only_idtrack", "elsewhere", "tier2_only", "b")
    assert a == b
    c = pd.read_csv(tmp_path / "a" / "c.tsv", sep="\t")
    assert [k for k in CP.CLASSES if k in c.columns] == list(CP.CLASSES)
    assert all(c[k].dtype.kind == "i" for k in CP.CLASSES)
    s = pd.read_csv(tmp_path / "a" / "s.tsv", sep="\t")
    assert all(s[k].dtype.kind == "i" for k in JG.VERDICTS)
    r = pd.read_csv(tmp_path / "b" / "r.tsv", sep="\t")
    assert set(r.tier) == {"tier1"} and set(r.fold) == {"open"}


def test_no_command_of_the_records_experiments_has_a_default_that_names_a_version():
    # a version or label is given (the steps pass the installed IDTrack's version): a default naming one would label
    # another version's answers with it (an empty default, none given, is refused where it is needed)
    import ast
    import os
    import re

    root = os.path.join(os.path.dirname(__file__), "..", "src", "idtrack_reproducibility", "experiments")
    options = {"--label", "--version", "--idtrack-version", "--idtrack"}
    found = []
    for e in ("record", "connected", "recount", "rebuild", "expression_twice", "integration", "vocabularies",
              "authority_record"):
        for name in sorted(os.listdir(os.path.join(root, e))):
            if not name.endswith(".py"):
                continue
            tree = ast.parse(open(os.path.join(root, e, name)).read())
            for n in ast.walk(tree):
                if not (isinstance(n, ast.Call) and getattr(n.func, "attr", "") == "add_argument"):
                    continue
                names = {a.value for a in n.args if isinstance(a, ast.Constant)}
                for k in n.keywords:
                    v = k.value.value if k.arg == "default" and isinstance(k.value, ast.Constant) else None
                    if isinstance(v, str) and v and (names & options or re.match(r"v?\d+\.\d+\.\d+", v)):
                        found.append(f"{e}/{name}:{n.lineno} {sorted(names)} default {v!r}")
    assert not found, found


def test_the_answers_are_named_by_the_label_compare_and_the_declaration_name(tmp_path, monkeypatch):
    # the writer, the step's declaration and compare's `--version` name the file by the run's label; the installed
    # version is recorded in its meta
    import json
    import os
    import types

    from idtrack_reproducibility.experiments.rebuild import answers as AN
    from idtrack_reproducibility.experiments.rebuild import steps as STP

    api = types.SimpleNamespace(load=lambda path: object())
    monkeypatch.setattr(AN, "import_idtrack", lambda: (types.SimpleNamespace(API=api), dict(version="9.9.9",
                                                                                            commit="c")))
    monkeypatch.setattr(AN, "ask", lambda *a: dict(status="none"))
    monkeypatch.setattr(AN.ST, "products", lambda organism: str(tmp_path))
    (tmp_path / "answer_queries.tsv").write_text("session\tgene_id\told_release\tnew_release\tfold\n"
                                                "1\tG1\t80\t81\topen\n")
    (tmp_path / "g.npz").write_text("")
    step = next(s for s in STP.STEPS if s.name == "answers")
    sub = {"{organism}": "homo_sapiens", "{graph}": str(tmp_path / "g.npz"), "{label}": "run-label"}
    args = [sub.get(a, a) for a in step.args]
    AN.main(args)
    declared = sorted(os.path.basename(w.replace("{label}", "run-label")) for w in step.writes)
    assert sorted(x for x in os.listdir(tmp_path) if x.startswith("answers_")) == declared
    assert json.load(open(tmp_path / "answers_run-label.json"))["idtrack"] == "9.9.9"
    compare = next(s for s in STP.STEPS if s.name == "compare")
    assert compare.args[compare.args.index("--version") + 1] == "{label}"
