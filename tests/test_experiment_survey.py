"""The survey of public deposits: its store, frame, reader, stated release, byte ranges, sample and dating, on invented
inputs (no network, no IDTrack)."""
import csv
import datetime
import gzip
import io
import json
import os
import tarfile

import pytest

from idtrack_reproducibility.experiments.survey import dating as D
from idtrack_reproducibility.experiments.survey import frame as F
from idtrack_reproducibility.experiments.survey import pilot as P
from idtrack_reproducibility.experiments.survey import ranges as RG
from idtrack_reproducibility.experiments.survey import reader as R
from idtrack_reproducibility.experiments.survey import stated as ST
from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.families.g import client as K


class Resp:
    def __init__(self, status, content, headers=None):
        self.status_code, self.content, self.headers = status, content, headers or {}


class Sess:
    """Answers by URL (and Range header): {url or (url, range): Resp}; records every call."""

    def __init__(self, answers):
        self.answers, self.calls = answers, []

    def request(self, method, url, **kw):
        rng = (kw.get("headers") or {}).get("Range")
        self.calls.append((url, rng, kw.get("params")))
        r = self.answers.get((url, rng), self.answers.get(url))
        if callable(r):
            return r(url, rng)
        return r


def fetcher_with(tmp_path, answers):
    sess = Sess(answers)
    client = K.Client(session_factory=lambda: sess, sleep=lambda s: None, hosts=S.HOSTS, group_of=S.group_of)
    return S.Fetcher(store=S.Store(str(tmp_path / "raw")), client=client), sess


URL = S.FTP + "series/GSE1nnn/GSE1000/suppl/GSE1000_features.tsv.gz"


# ---------------------------------------------------------------------------------------------------------- store

def test_a_stored_file_is_not_asked_again_and_lies_under_its_accession(tmp_path):
    f, sess = fetcher_with(tmp_path, {URL: Resp(200, b"abc", {"Content-Length": "3"})})
    r1 = f.get(URL, "GSE1000/GSE1000_features.tsv.gz", "GSE1000")
    r2 = f.get(URL, "GSE1000/GSE1000_features.tsv.gz", "GSE1000")
    assert len(sess.calls) == 1 and r1 == r2
    assert (tmp_path / "raw" / "GSE1000" / "GSE1000_features.tsv.gz").read_bytes() == b"abc"
    rows = [json.loads(x) for x in open(tmp_path / "raw" / "index.jsonl")]
    assert len(rows) == 1 and rows[0]["sha256"] and rows[0]["qids"] == ["GSE1000"] and rows[0]["bytes"] == 3
    assert S.Store(str(tmp_path / "raw")).has("GSE1000/GSE1000_features.tsv.gz")  # read back from the index


def test_failed_and_short_responses_are_kept_under_names_of_their_own(tmp_path):
    f, sess = fetcher_with(tmp_path, {URL: Resp(200, b"ab", {"Content-Length": "3"})})
    r = f.get(URL, "GSE1000/x.tsv.gz", "GSE1000")
    assert r["error"].startswith("partial") and ".partial-" in r["file"]
    assert not f.store.has("GSE1000/x.tsv.gz") and not (tmp_path / "raw" / "GSE1000" / "x.tsv.gz").exists()
    sess.answers[URL] = Resp(200, b"abc", {"Content-Length": "3"})
    r = f.get(URL, "GSE1000/x.tsv.gz", "GSE1000")  # asked again: a partial answer is not an answer
    assert r["file"] == "GSE1000/x.tsv.gz" and len(sess.calls) == 2
    missing = S.FTP + "series/GSE1nnn/GSE1000/suppl/none.txt"
    sess.answers[missing] = Resp(404, b"not found")
    r = f.get(missing, "GSE1000/none.txt", "GSE1000")
    assert r["http_status"] == 404 and ".failed-" in r["file"]
    f.get(missing, "GSE1000/none.txt", "GSE1000")
    assert len(sess.calls) == 3  # a 404 says the file is not there: not asked again
    assert sorted(os.listdir(tmp_path / "raw" / "GSE1000"))[0].startswith("none.txt.failed-")


def test_a_range_is_its_own_request(tmp_path):
    f, sess = fetcher_with(tmp_path, {URL: Resp(200, b"abcdef"), (URL, "bytes=0-1"): Resp(206, b"ab")})
    f.get(URL, "GSE1000/a", "GSE1000")
    r = f.get(URL, "GSE1000/a.range-0-1", "GSE1000", byte_range=(0, 1))
    assert r["http_status"] == 206 and f.store.read("GSE1000/a.range-0-1") == b"ab" and len(sess.calls) == 2


def test_hosts_are_ncbis_only():
    assert S.group_of(S.EUTILS + "esearch.fcgi") == "ncbi_eutils" and S.group_of(URL) == "ncbi_ftp"
    assert S.HOSTS["ncbi_eutils"].interval >= 1 / 3 and S.HOSTS["ncbi_ftp"].interval >= 1.0
    with pytest.raises(ValueError):
        S.group_of("https://example.org/x")


def test_ncbi_hours():
    e = S.EASTERN
    assert not S.in_ncbi_hours(datetime.datetime(2026, 11, 30, 12, 0, tzinfo=e))  # Monday noon
    assert S.in_ncbi_hours(datetime.datetime(2026, 11, 30, 22, 0, tzinfo=e))
    assert S.in_ncbi_hours(datetime.datetime(2026, 12, 1, 4, 59, tzinfo=e))
    assert S.in_ncbi_hours(datetime.datetime(2026, 12, 5, 12, 0, tzinfo=e))  # Saturday


def test_a_fetcher_keeping_ncbis_hours_waits_only_for_a_request_it_asks(tmp_path, monkeypatch):
    waits = []
    monkeypatch.setattr(S, "wait_for_ncbi_hours", lambda: waits.append(1))
    f, sess = fetcher_with(tmp_path, {URL: Resp(200, b"abc", {"Content-Length": "3"}),
                                      (URL, "bytes=0-1"): Resp(206, b"ab")})
    f.keep_ncbi_hours = True
    f.get(URL, "GSE1000/a", "GSE1000")
    f.get(URL, "GSE1000/a.range-0-1", "GSE1000", byte_range=(0, 1))
    assert len(waits) == 2 and len(sess.calls) == 2  # each asked: each waited for
    f.get(URL, "GSE1000/a", "GSE1000")
    f.get(URL, "GSE1000/a.range-0-1", "GSE1000", byte_range=(0, 1))
    assert len(waits) == 2 and len(sess.calls) == 2  # both stored: read without waiting
    f.get(URL, "GSE1000/a.range-0-2", "GSE1000", byte_range=(0, 2))
    assert len(waits) == 3  # a range not stored is a request of its own


# ---------------------------------------------------------------------------------------------------------- frame

LISTING = """<pre>Name    Last modified   Size  <hr><a href="/geo/series/GSE1nnn/GSE1000/">Parent Directory</a>   -
<a href="GSE1000_RAW.tar">GSE1000_RAW.tar</a>                2025-01-01 00:46  1.2G
<a href="GSE1000_features.tsv.gz">GSE1000_features.tsv.gz</a>        2020-04-06 16:08  298K
<a href="GSE1000_matrix.mtx.gz">GSE1000_matrix.mtx.gz</a>          2020-04-06 16:08  467M
<a href="filelist.txt">filelist.txt</a>                     2025-01-01 00:46  2.8K
<hr></pre>"""
FILELIST = ("#Archive/File\tName\tTime\tSize\tType\nArchive\tGSE1000_RAW.tar\t01/01/2025 00:46:15\t1276231680\tTAR\n"
            "File\tGSM5_a_barcodes.tsv.gz\t05/11/2023 00:33:47\t82399\tTSV\n"
            "File\tGSM5_a_features.tsv.gz\t05/11/2023 00:33:49\t333437\tTSV\n"
            "File\tGSM5_a_matrix.mtx.gz\t05/11/2023 00:33:49\t230964077\tMTX\n"
            "File\tGSM6_b.h5\t05/11/2023 00:33:49\t1000\tH5\n")


def test_range_folders_follow_geo():
    assert F.range_folder("GSE149689") == "GSE149nnn" and F.range_folder("GSE1000") == "GSE1nnn"
    assert F.range_folder("GSE999") == "GSEnnn" and F.range_folder("GSM8702816") == "GSM8702nnn"
    assert F.sample_url("GSM8702816", "x.gz").endswith("/geo/samples/GSM8702nnn/GSM8702816/suppl/x.gz")


def test_listing_filelist_and_kinds():
    rows = F.parse_listing(LISTING)
    assert [r[0] for r in rows] == ["GSE1000_RAW.tar", "GSE1000_features.tsv.gz", "GSE1000_matrix.mtx.gz",
                                    "filelist.txt"]
    assert rows[1][2] == 298 * 1024 and rows[0][2] == int(1.2 * 1024 ** 3)
    fl = F.parse_filelist(FILELIST)
    assert len(fl) == 4 and fl[1] == ("GSM5_a_features.tsv.gz", "05/11/2023 00:33:49", 333437, "TSV")
    kinds = {n: F.file_kind(n, s) for n, s in [("a_features.tsv.gz", 3e5), ("genes.tsv", 1e5), ("x_gene.tsv.gz", 1e5),
                                                ("a_barcodes.tsv.gz", 1), ("m.mtx.gz", 1), ("f.h5", 1), ("f.h5ad", 1),
                                                ("f.loom", 1), ("b.tar.gz", 1), ("o.rds.gz", 1), ("c.txt.gz", 1),
                                                ("big_genes.txt.gz", 9e8), ("p.png", 1)]}
    assert kinds == {"a_features.tsv.gz": "list", "genes.tsv": "list", "x_gene.tsv.gz": "list",
                     "a_barcodes.tsv.gz": "barcodes", "m.mtx.gz": "mtx", "f.h5": "h5", "f.h5ad": "h5ad",
                     "f.loom": "loom", "b.tar.gz": "bundle", "o.rds.gz": "rds", "c.txt.gz": "table",
                     "big_genes.txt.gz": "table", "p.png": "other"}


def test_series_files_read_the_listing_and_the_archives_members(tmp_path):
    base = F.series_url("GSE1000")
    f, _ = fetcher_with(tmp_path, {base: Resp(200, LISTING.encode()), base + "filelist.txt": Resp(200, FILELIST.encode())})
    files, status = F.series_files(f, "GSE1000")
    assert status == "ok"
    by = {x["name"]: x for x in files}
    assert by["GSE1000_features.tsv.gz"]["where"] == "series" and not by["GSE1000_features.tsv.gz"]["exact"]
    assert by["GSM5_a_features.tsv.gz"]["where"] == "GSM5" and by["GSM5_a_features.tsv.gz"]["exact"]
    assert by["GSM5_a_features.tsv.gz"]["url"] == F.sample_url("GSM5", "GSM5_a_features.tsv.gz")
    assert F.holding(files)[0] == "alone"
    assert sorted(F.list_files(files)) == ["GSM5", "series"]
    assert F.holding([dict(kind="h5")])[0] == "range" and F.holding([dict(kind="table")])[0] == "table"
    assert F.holding([dict(kind="rds")])[0] == "none" and F.holding([])[0] == "none"


def test_a_refused_summary_page_is_asked_again_in_parts(tmp_path):
    def answer(url, rng):
        raise AssertionError("not used")

    calls = []

    class Fake:
        store = S.Store(str(tmp_path / "raw"))

        def eutils(self, what, name, params):
            ids = params["id"].split(",")
            calls.append(len(ids))
            body = ({"eutilsresult": {"ERROR": "too large"}} if len(ids) > 1 and "200000009" in ids else
                    {"result": {i: {"uid": i, "accession": f"GSE{int(i[1:])}", "pdat": "2020/01/02",
                                    "taxon": "Homo sapiens"} for i in ids if i != "200000009"}})
            self.store.put(dict(request_id=name, endpoint=f"_eutils/{name}.json", http_status=200, error=None),
                           json.dumps(body).encode(), "json", {})
            return self.store.by_name[f"_eutils/{name}.json"]

    ids = [f"2{n:08d}" for n in range(1, 21)]
    out = F.summaries(Fake(), "d", ids, "0", log=lambda *a: None)
    assert [r["accession"] for r in out] == [f"GSE{n}" for n in range(1, 21)]
    assert [r for r in out if r.get("summarized") is False][0]["accession"] == "GSE9"
    assert calls[0] == 20 and 2 in calls and 1 in calls


# ---------------------------------------------------------------------------------------------------------- reader

def gz(text):
    return gzip.compress(text.encode())


def test_reader_reads_a_vendor_features_file():
    text = ("ENSG00000243485\tMIR1302-2HG\tGene Expression\nENSG00000237613.2\tFAM138A\tGene Expression\n"
            "ENSMUSG00000051951\tXkr4\tGene Expression\nEGFP\tEGFP\tGene Expression\nERCC-00002\tERCC-00002\tGene Expression\n"
            "CD3_TotalSeqB\tCD3\tAntibody Capture\nENSG00000000003\tTSPAN6\tGene Expression\n")
    r = R.read_list(gz(text), "features.tsv.gz")
    assert r["form"] == "ensembl" and r["header"] is False and r["main_organism"] == "homo_sapiens"
    assert r["ids"]["homo_sapiens"] == ["ENSG00000243485", "ENSG00000237613", "ENSG00000000003"]
    assert r["symbols"]["homo_sapiens"] == ["MIR1302-2HG", "FAM138A", "TSPAN6"]
    assert r["versioned"] == 1
    assert r["set_apart"] == {"type:Antibody Capture": 1, "spike_in": 1, "no_identifier_form": 1, "second_organism": 1}


def test_reader_reads_a_mixed_reference_and_a_header():
    text = ("gene_id,gene_name\nGRCh38_ENSG00000000003,GRCh38_TSPAN6\nGRCh38_ENSG00000000005,GRCh38_TNMD\n"
            "mm10___ENSMUSG00000051951,mm10___Xkr4\n")
    r = R.read_list(text.encode(), "genes.csv")
    assert r["header"] is True and r["delimiter"] == "comma" and r["rows"] == 3
    assert r["ids"]["homo_sapiens"] == ["ENSG00000000003", "ENSG00000000005"]
    assert r["symbols"]["homo_sapiens"] == ["TSPAN6", "TNMD"] and r["symbols"]["mus_musculus"] == ["Xkr4"]
    assert r["genome_prefixes"] == {"GRCh38": 2, "mm10": 1} and r["set_apart"] == {"second_organism": 1}


def test_reader_reads_symbols_with_row_numbers_and_other_schemes():
    r = R.read_list(b'"","x"\n"1","TP53"\n"2","BRCA1"\n"3","EGFR"\n', "genes.csv")
    assert r["form"] == "symbols" and r["header"] is True and r["symbols"]["_unknown"] == ["TP53", "BRCA1", "EGFR"]
    r = R.read_list(b"Xkr4\tXkr4\tGene Expression\nRp1\tRp1\tGene Expression\n", "features.tsv")
    assert r["form"] == "symbols" and r["header"] is False and r["symbols"]["_unknown"] == ["Xkr4", "Rp1"]
    r = R.read_list(b"7157\tTP53\n672\tBRCA1\n1956\tEGFR\n", "genes.tsv")
    assert r["form"] == "other:ncbi_gene"
    r = R.read_list(b"", "genes.tsv")
    assert r["problem"] == "empty"


def test_prefixes_come_from_ensembls_table():
    assert R.species_of("ENS") == "Homo sapiens" and R.species_of("ENSMUS") == "Mus musculus"
    assert R.organism_key(R.species_of("ENSSSC")) == "sus_scrofa" and R.species_of("ENSXXXQ") is None
    assert R.ensembl_of("ENSGALG00000000003.4") == (None, "ENSGALG00000000003", "4", "ENSGAL")


# ---------------------------------------------------------------------------------------------------------- stated

def soft(lines):
    return gzip.compress(("^SERIES = GSE1\n!Series_title = t\n^SAMPLE = GSM1\n" + "\n".join(lines) + "\n").encode())


@pytest.mark.parametrize("line,orgs,want", [
    ("!Sample_data_processing = aligned to cellranger reference GRCh38 (v 3.0.0).", ["homo_sapiens"], {"homo_sapiens": ["93"]}),
    ("!Sample_data_processing = refdata-gex-GRCh38-2020-A", ["homo_sapiens"], {"homo_sapiens": ["98"]}),
    ("!Sample_data_processing = reference mm10-2020-A", ["mus_musculus"], {"mus_musculus": ["98"]}),
    ("!Sample_data_processing = 10x reference 2024-A", ["mus_musculus"], {"mus_musculus": ["110"]}),
    ("!Sample_data_processing = annotation GENCODE vM23", ["mus_musculus"], {"mus_musculus": ["98"]}),
    ("!Sample_data_processing = gencode.v32.annotation.gtf", ["homo_sapiens"], {"homo_sapiens": ["98"]}),
    ("!Sample_data_processing = Homo_sapiens.GRCh38.104.gtf", ["homo_sapiens"], {"homo_sapiens": ["104"]}),
    ("!Sample_data_processing = Ensembl release 102 genes", ["mus_musculus"], {"mus_musculus": ["102"]}),
    ("!Sample_data_processing = aligned to GRCh38.96/hg38", ["homo_sapiens", "mus_musculus"], {"homo_sapiens": ["96"]}),
    ("!Sample_data_processing = content: mm10_GRCm38.96", ["homo_sapiens", "mus_musculus"], {"mus_musculus": ["96"]}),
    ("!Sample_data_processing = Mus_musculus.GRCm38.102.gtf", ["homo_sapiens", "mus_musculus"], {"mus_musculus": ["102"]}),
    ("!Sample_data_processing = reference GRCh38-3.0.0 and hg19 (v 1.2.0)", ["homo_sapiens"],
     {"homo_sapiens": ["82", "93"]}),
])
def test_stated_patterns(line, orgs, want):
    st = ST.statement(soft([line]), orgs)
    assert st["stated"] and {o: sorted(v) for o, v in st["releases"].items()} == want


def test_an_assembly_or_a_software_version_is_not_a_release():
    st = ST.statement(soft(["!Sample_data_processing = Genome_build: GRCh38",
                            "!Sample_data_processing = Cell Ranger v3.0.2 count",
                            "!Sample_title = Ensembl 98 in a field not read"]), ["homo_sapiens"])
    assert not st["stated"] and st["assemblies"] == {"GRCh38": 1} and st["software"] == {"3.0.2": 1}


def test_the_head_of_a_soft_file_is_read_as_far_as_it_goes():
    whole = soft(["!Sample_data_processing = refdata-gex-GRCh38-2020-A"] + [f"!Sample_description = row {i}" for i in range(5000)])
    st = ST.statement(whole[:len(whole) // 2], ["homo_sapiens"])
    assert st["soft_partial"] and st["releases"] == {"homo_sapiens": {"98": st["releases"]["homo_sapiens"]["98"]}}
    assert not ST.statement(whole, ["homo_sapiens"])["soft_partial"]


# ---------------------------------------------------------------------------------------------------------- ranges

def make_tar(members):
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w", format=tarfile.USTAR_FORMAT) as t:
        for name, data in members:
            ti = tarfile.TarInfo(name)
            ti.size = len(data)
            t.addfile(ti, io.BytesIO(data))
    return buf.getvalue()


def test_a_tar_member_is_read_by_one_range(tmp_path):
    members = [("GSM5_a_barcodes.tsv.gz", b"x" * 700), ("GSM5_a_features.tsv.gz", b"FEATURES"), ("GSM5_m.mtx.gz", b"m" * 10)]
    tar = make_tar(members)
    url = S.FTP + "series/GSE1nnn/GSE1000/suppl/GSE1000_RAW.tar"

    def ranged(u, rng):
        a, b = (int(x) for x in rng.split("=")[1].split("-"))
        return Resp(206, tar[a:b + 1], {"Content-Length": str(b + 1 - a)})

    f, sess = fetcher_with(tmp_path, {url: ranged})
    data, cost = RG.tar_member(f, "GSE1000", url, "GSE1000_RAW.tar", [(n, len(d)) for n, d in members],
                               "GSM5_a_features.tsv.gz")
    assert data == b"FEATURES" and cost["requests"] == 1 and cost["problem"] is None
    assert RG.tar_offsets([("a", 700), ("b", 8)]) == {"a": (0, 700), "b": (1536, 8)}
    _, cost = RG.tar_member(f, "GSE1000", url, "GSE1000_RAW.tar", [("GSM5_a_features.tsv.gz", 8)],
                            "GSM5_a_features.tsv.gz")
    assert cost["problem"].startswith("header at 0 names 'GSM5_a_barcodes.tsv.gz'")  # a wrong order is caught


def test_a_range_file_reads_blocks_once(tmp_path):
    blob = bytes(range(256)) * 10
    url = S.FTP + "samples/GSM5nnn/GSM5000/suppl/x.h5"

    def ranged(u, rng):
        a, b = (int(x) for x in rng.split("=")[1].split("-"))
        return Resp(206, blob[a:b + 1])

    f, sess = fetcher_with(tmp_path, {url: ranged})
    rf = RG.RangeFile(f, url, "x.h5", "GSM5000", len(blob), block=1000)
    rf.seek(990)
    assert rf.read(20) == blob[990:1010] and rf.requests == 2
    rf.seek(5)
    assert rf.read(3) == blob[5:8] and rf.requests == 2  # blocks are asked once
    rf.seek(-2, 2)
    assert rf.read(10) == blob[-2:]


# ---------------------------------------------------------------------------------------------------------- sample

def test_the_sample_is_seeded_and_stratified():
    uni = [dict(accession=f"GSE{i}", year=2015 + i % 12, organisms=[["Homo sapiens"], ["Mus musculus"],
                                                                     ["Homo sapiens", "Mus musculus"]][(i // 12) % 3])
           for i in range(2000)]
    a, b = P.draw(uni), P.draw(uni)
    assert a == b and len(a) == 36 * P.PER_STRATUM
    assert {s["stratum"] for s in a} == {f"{y}_{g}" for y in range(2015, 2027) for g in ("homo_sapiens", "mus_musculus", "other")}
    small = [dict(accession="GSE1", year=2015, organisms=["Danio rerio"])]
    assert P.draw(small)[0]["stratum_size"] == 1 and P.draw(small)[0]["stratum"] == "2015_other"


def test_lists_are_chosen_one_per_sample():
    files = [dict(kind="list", where=f"GSM{i}", name=f"GSM{i}_{x}_features.tsv.gz", url="u") for i in range(6) for x in "ab"]
    got = P.choose_lists(files, "GSE1")
    assert len(got) == 3 and len({g["where"] for g in got}) == 3 and all(g["name"].endswith("_a_features.tsv.gz") for g in got)
    assert got == P.choose_lists(files, "GSE1")


# ---------------------------------------------------------------------------------------------------------- dating

class FakeInference:
    def __init__(self, band, counts, identifiers, not_found, margin):
        self.band, self.counts, self.identifiers, self.not_found, self.margin = band, counts, identifiers, not_found, margin


class FakeAPI:
    def source_inference(self, values, mode):
        assert mode == "release"
        if values == ["nothing"]:
            raise ValueError("None of the 1 identifiers counts at any origin")
        return FakeInference((98, 97, 99), ((98, 10), (97, 10), (99, 9)), 10, 1, 4)


def test_a_dating_row():
    row = D.date_one(FakeAPI(), ["a", "b"])
    assert row["band"] == [97, 98, 99] and row["band_lo"] == 97 and row["band_hi"] == 99 and row["band_n"] == 3
    assert "best" not in row and "count_best" not in row  # the band is the datum
    assert row["counts"] == {"98": 10, "97": 10, "99": 9} and row["not_found"] == 1 and row["margin"] == 4
    assert D.date_one(FakeAPI(), ["nothing"])["error"].startswith("ValueError")
    assert D.date_one(FakeAPI(), []) == {"n": 0}
    assert D.content_of({"ids": ["a"], "symbols": ["b"]}) != D.content_of({"ids": ["a", "b"], "symbols": []})


def _fake_idtrack(monkeypatch, version, commit, asked):
    """An installed IDTrack made: its version and commit, and an API whose dating records each list it is asked."""
    import sys
    import types

    class API(FakeAPI):
        @staticmethod
        def load(path):
            return API()

        def source_inference(self, values, mode):
            asked.append(tuple(values))
            return super().source_inference(values, mode)
    pkg, ver = types.ModuleType("idtrack"), types.ModuleType("idtrack._version")
    ver.package_version, ver.package_commit = (lambda: version), (lambda: commit)
    pkg.API, pkg._version = API, ver
    monkeypatch.setitem(sys.modules, "idtrack", pkg)
    monkeypatch.setitem(sys.modules, "idtrack._version", ver)


def _dating_inputs(tmp_path, lists):
    readings = tmp_path / "readings.jsonl"
    readings.write_text("".join(json.dumps(dict(list=n, series="GSE1", where="series", organism="homo_sapiens",
                                                 ids=[n], symbols=[])) + "\n" for n in lists))
    graph = tmp_path / "graphs" / "graph_homo_sapiens.npz"
    graph.parent.mkdir()
    graph.write_bytes(b"")
    out = tmp_path / "datings_homo_sapiens.jsonl"
    return ["--readings", str(readings), "--out", str(out), "--graph", f"homo_sapiens={graph}"], out


def test_the_dating_continues_only_its_own_versions_rows_and_a_force_dates_every_list_again(tmp_path, monkeypatch):
    """The dating resumes on the rows of the IDTrack that runs (version and commit); a file that holds rows of another
    IDTrack is refused unless forced, and a forced run writes every list again into a new file that replaces the old
    one when complete. Both steps that run it declare the force, so that the spine never stamps old rows current."""
    from idtrack_reproducibility.experiments.survey import steps as SS
    asked = []
    _fake_idtrack(monkeypatch, "0.2.0", "c0ffee", asked)
    args, out = _dating_inputs(tmp_path, ["a", "b"])
    old = [json.dumps(dict(list=n, series="GSE1", where="series", organism="homo_sapiens", content=D.content_of(
        dict(ids=[n], symbols=[])), idtrack="0.1.3", idtrack_commit="ac7fd58", ids_band=[90])) + "\n" for n in "ab"]
    out.write_text("".join(old))
    with pytest.raises(SystemExit) as e:
        D.main(args)
    assert e.value.code not in (0, None) and out.read_text() == "".join(old) and asked == []
    assert D.main(args + ["--force"]) == 0
    rows = _read_jsonl(out)
    assert [(r["list"], r["idtrack"], r["idtrack_commit"]) for r in rows] == [("a", "0.2.0", "c0ffee"),
                                                                              ("b", "0.2.0", "c0ffee")]
    assert not os.path.exists(str(out) + ".new") and asked == [("a",), ("b",)]
    # resumed on its own rows: nothing is asked again
    assert D.main(args) == 0 and asked == [("a",), ("b",)] and len(_read_jsonl(out)) == 2
    # a forced run that stopped left its new file: the next forced run begins it again
    with open(str(out) + ".new", "w") as fh:
        fh.write(json.dumps(dict(rows[0], idtrack="0.1.3")) + "\n")
    assert D.main(args + ["--force"]) == 0 and len(asked) == 4
    assert [r["idtrack"] for r in _read_jsonl(out)] == ["0.2.0", "0.2.0"]
    for name in ("dating", "census_dating"):
        assert next(s for s in SS.STEPS if s.name == name).force == "--force"


def test_a_dating_cut_by_a_stopped_run_is_resumed(tmp_path, monkeypatch):
    """A row cut by a run that was stopped while writing it is skipped on resuming (never a crash), and its list is
    dated again."""
    asked = []
    _fake_idtrack(monkeypatch, "0.2.0", "c0ffee", asked)
    args, out = _dating_inputs(tmp_path, ["a", "b"])
    assert D.main(args) == 0
    lines = out.read_text().splitlines(keepends=True)
    out.write_text(lines[0] + lines[1][:20])
    assert D.main(args) == 0
    assert asked == [("a",), ("b",), ("b",)]


def test_the_census_analysis_reads_the_dating_steps_own_files_alone(data_root):
    """The analysis reads IDTrack's datings from the files the step `census_dating` declares, one per organism; a file
    of a run sharded by hand under the same label is not read and never overrides the step's rows."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import census as CE
    from idtrack_reproducibility.experiments.survey import steps as SS
    folder = os.path.join(CE.rec("datings"), "idtrack-9.9.9")
    _jsonl(os.path.join(folder, "homo_sapiens_0of1.jsonl"), [dict(list="L1", ids_band=[98]), dict(list="L2")])
    _jsonl(os.path.join(folder, "mus_musculus_0of1.jsonl"), [dict(list="L3", ids_band=[99])])
    _jsonl(os.path.join(folder, "homo_sapiens_0of6.jsonl"), [dict(list="L1", ids_band=[90])])
    _jsonl(os.path.join(folder, "homo_sapiens_5of6.jsonl"), [dict(list="L9", ids_band=[90])])
    rows = AN.datings("idtrack-9.9.9")
    got = sorted((r["list"], tuple(r.get("ids_band", ()))) for r in rows)
    assert got == [("L1", (98,)), ("L2", ()), ("L3", (99,))]
    step = next(s for s in SS.STEPS if s.name == "census_dating")
    assert step.writes == ("records/census/datings/idtrack-{label}/{organism}" + AN.DATINGS_FILE,)
    assert step.args[step.args.index("--out") + 1].endswith("/{organism}" + AN.DATINGS_FILE)


def _fake_converter(monkeypatch, asked, version="0.2.0"):
    """An installed IDTrack made for the conversions: each string's best target is the string itself, upper-cased;
    `asked` records (release, strings) of every call."""
    import sys
    import types

    class Result:
        def __init__(self, s):
            self.status, self.s = "converted", s

        def view(self, name):
            return [types.SimpleNamespace(target=self.s.upper())]

    class API:
        @staticmethod
        def load(path):
            return API()

        def convert_many(self, strings, from_release, to_release):
            asked.append((from_release, tuple(strings)))
            return [Result(s) for s in strings]
    pkg, ver = types.ModuleType("idtrack"), types.ModuleType("idtrack._version")
    ver.package_version, ver.package_commit = (lambda: version), (lambda: "c0ffee")
    pkg.API, pkg._version = API, ver
    monkeypatch.setitem(sys.modules, "idtrack", pkg)
    monkeypatch.setitem(sys.modules, "idtrack._version", ver)


def test_a_conversion_table_is_kept_only_where_it_was_made_from_the_present_plan_target_and_code(data_root,
                                                                                                 monkeypatch):
    """A conversion table carries the digest of what it was made from (the plan's strings, the target release, the
    module's code, the IDTrack that answered) and a run skips a release only where its table carries the present
    digest: a string added to the plan, or another target, makes every table again. A table that lacks a string of the
    plan is refused by the analysis, never read as no answer."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import conversions as CV
    asked = []
    _fake_converter(monkeypatch, asked)
    label, org = "idtrack-9.9.9", "homo_sapiens"
    contents = dict(c1=dict(ids=["g1", "g2"], symbols=[]), c2=dict(ids=["g3"], symbols=[]))
    dated = [dict(organism=org, content="c1", ids_band=[97, 98])]
    CV.plan(label, dated, contents.get)
    CV.run(label, org, "graph.npz")
    assert len(asked) == 3 and {r for r, _ in asked} == {97, 98, None}
    assert AN.Codes(label, org).answer(98, 0) == "G1#converted"
    CV.run(label, org, "graph.npz")  # every table made from the present plan: nothing is asked again
    assert len(asked) == 3
    CV.plan(label, dated + [dict(organism=org, content="c2", ids_band=[98])], contents.get)  # the plan grows
    CV.run(label, org, "graph.npz")
    assert len(asked) == 6 and all(len(s) == 3 for _, s in asked[3:])
    codes = AN.Codes(label, org)
    assert codes.answer(97, codes.index["g3"]) == "G3#converted"
    monkeypatch.setattr(CV, "TARGET", CV.TARGET + 1)  # another target release
    CV.run(label, org, "graph.npz")
    assert len(asked) == 9
    # a table that lacks a planned string is refused
    path = os.path.join(CV.folder(label, org), "98.json.gz")
    with gzip.open(path, "rt") as fh:
        digest, answers = CV.read_table(fh)
    with gzip.open(path, "wt") as fh:
        CV.write_table(fh, {k: v for k, v in answers.items() if k != "g3"}, digest)
    with pytest.raises(ValueError, match="98"):
        AN.Codes(label, org)


def test_the_shards_of_the_conversions_make_each_planned_table_once_and_their_steps_name_it(data_root, monkeypatch):
    """`--shard i/n` makes the tables of the releases r with r % n == i (`none` with shard 0); the five shards together
    make every planned table once, and each table lies under the declared writes of its own shard's step alone."""
    import fnmatch

    from idtrack_reproducibility.experiments.survey import conversions as CV
    from idtrack_reproducibility.experiments.survey import steps as SV
    asked = []
    _fake_converter(monkeypatch, asked)
    label, org = "idtrack-9.9.9", "homo_sapiens"
    dated = [dict(organism=org, content="c1", ids_band=list(range(94, 112)))]
    CV.plan(label, dated, dict(c1=dict(ids=["g1"], symbols=[])).get)
    planned = json.load(open(os.path.join(CV.folder(label, org), "plan.json")))["releases"]
    for i in range(SV.SHARDS):
        before = len(asked)
        CV.run(label, org, "graph.npz", (i, SV.SHARDS))
        made = {r for r, _ in asked[before:]}
        assert made == {r for r in planned if r != "none" and r % SV.SHARDS == i} | ({None} if i == 0 else set())
    assert sorted(r for r, _ in asked if r is not None) == sorted(r for r in planned if r != "none")
    steps = {s.name: s for s in SV.STEPS
             if s.name.startswith("census_conversions_") and s.name.endswith(f"of{SV.SHARDS}")}
    assert len(steps) == SV.SHARDS and all(set(s.organisms) == set(SV.SHARDED) for s in steps.values())
    for r in planned:
        rel = f"records/census/conversions/{label}/{org}/{r}.json.gz"
        under = [n for n, s in steps.items()
                 if any(fnmatch.fnmatch(rel, w.replace("{label}", label[len("idtrack-"):]).replace("{organism}", org))
                        for w in s.writes)]
        assert under == [f"census_conversions_{(0 if r == 'none' else r) % SV.SHARDS}of{SV.SHARDS}"], (r, under)


def test_a_member_of_a_compressed_tar_is_read_from_its_head(tmp_path):
    import random as _r
    rng = _r.Random(1)
    noise = bytes(rng.randrange(256) for _ in range(5000))  # incompressible: the member lies past one range
    matrix = bytes(rng.randrange(256) for _ in range(20000))
    tgz = gzip.compress(make_tar([("s/barcodes.tsv.gz", noise), ("s/features.tsv.gz", b"F" * 10), ("s/matrix.mtx.gz", matrix)]))
    url = S.FTP + "samples/GSM5nnn/GSM5000/suppl/GSM5000_s.tar.gz"

    def ranged(u, rng):
        a, b = (int(x) for x in rng.split("=")[1].split("-"))
        return Resp(206, tgz[a:b + 1])

    f, sess = fetcher_with(tmp_path, {url: ranged})
    data, cost = RG.bundle_member(f, "GSM5000", url, "GSM5000_s.tar.gz", len(tgz), lambda m: F.file_kind(m) == "list",
                                  step=2048)
    assert data == b"F" * 10 and cost["member"] == "s/features.tsv.gz" and cost["problem"] is None
    assert 1 < cost["requests"] < len(tgz) // 2048 + 1  # stopped before the archive's end


# ---------------------------------------------------------------------------------------------------------- census

def test_the_census_order_is_seeded_and_range_holdings_take_one_per_place(data_root):
    from idtrack_reproducibility.experiments.survey import census as CE
    uni = [dict(accession=f"GSE{i}") for i in range(50)]
    assert CE.order(uni) == CE.order(list(reversed(uni))) and CE.order(uni) != uni
    files = [dict(kind="h5ad", where="GSM1", name="a.h5ad", bytes=1), dict(kind="h5", where="GSM1", name="b.h5", bytes=1),
             dict(kind="bundle", where="GSM2", name="x_filtered_feature_bc_matrix.tar.gz", bytes=1),
             dict(kind="bundle", where="GSM3", name="peaks.tar.gz", bytes=1),
             dict(kind="h5", where="raw_tar", name="GPL1.h5", bytes=1)]
    by = CE.range_holdings(files)
    assert {w: f["name"] for w, f in by.items()} == {"GSM1": "b.h5", "GSM2": "x_filtered_feature_bc_matrix.tar.gz"}
    sha = CE.put_content(dict(organism="homo_sapiens", ids=["ENSG00000000003"], symbols=["TSPAN6"],
                              pairs=[["ENSG00000000003", "TSPAN6"]]))
    assert CE.get_content(sha)["pairs"] == [["ENSG00000000003", "TSPAN6"]]
    assert CE.put_content(CE.get_content(sha)) == sha  # one content, one file


def test_the_census_offline_steps_resume_and_a_force_writes_them_again(data_root, monkeypatch):
    from idtrack_reproducibility.experiments.survey import census as CE
    name = "range_lists/GSM1/a.tsv"  # a list read by ranges: its bytes lie under records/census/
    os.makedirs(os.path.dirname(CE.rec(name)))
    with open(CE.rec(name), "wb") as fh:
        fh.write(b"ENSG00000000003\tTSPAN6\nENSG00000000005\tTNMD\n")
    CE.append(CE.rec("fetches.jsonl"), dict(series="GSE1", where="GSM1", name="a.tsv", how="range", kind="table",
                                            stored=name))
    CE.append(CE.rec("series.jsonl"), dict(accession="GSE1", organisms=["Homo sapiens"]))
    universe, store = [dict(accession="GSE1", organisms=["Homo sapiens"])], S.Store()
    assert CE.step_read(store, universe) == 1
    first = CE.read_rows(CE.rec("readings.jsonl"))
    assert [r["n_ids"] for r in first] == [2]
    # the reader's code changes: a run that resumes keeps the row it holds; a forced run writes it again
    monkeypatch.setattr(CE.R, "read_list", lambda data, n: dict(main_organism="homo_sapiens", form="ensembl",
                                                                 ids={"homo_sapiens": ["ENSG00000000003"]}))
    assert CE.step_read(store, universe) == 0 and CE.read_rows(CE.rec("readings.jsonl")) == first
    assert CE.step_read(store, universe, force=True) == 1
    assert [r["n_ids"] for r in CE.read_rows(CE.rec("readings.jsonl"))] == [1]
    assert len(CE.read_rows(CE.rec("lists.jsonl"))) == 1 and not os.path.exists(CE.rec("lists.jsonl") + ".new")
    # a forced run that stopped left its new file: the next forced run begins it again, it is not continued
    CE.append(CE.rec("lists.jsonl") + ".new", dict(list=name))
    assert CE.step_read(store, universe, force=True) == 1
    # the other offline steps alike: one row per series, kept on a resumed run, written again by a forced one
    for step, out in ((CE.step_stated, "stated.jsonl"), (CE.step_labels, "labels.jsonl")):
        step(store)
        step(store)
        assert [r["accession"] for r in CE.read_rows(CE.rec(out))] == ["GSE1"]
        with open(CE.rec(out), "a") as fh:
            fh.write(json.dumps(dict(accession="GSE0")) + "\n")  # a row an earlier code wrote
        step(store, force=True)
        assert [r["accession"] for r in CE.read_rows(CE.rec(out))] == ["GSE1"]
    CE.step_fields(store, force=True)
    assert os.path.exists(CE.rec("file_fields.jsonl")) and CE.read_rows(CE.rec("file_fields.jsonl")) == []
    with pytest.raises(SystemExit):  # the fetch keeps its own skip: no force
        CE.main(["fetch", "--force"])
    # the second frame's and the bulk stratum's `read` alike (a store without their lists: nothing to read again)
    from idtrack_reproducibility.experiments.survey import arrayexpress as AE
    from idtrack_reproducibility.experiments.survey import bulk as BU
    for module, read in ((AE, lambda force: AE.read(store, force)), (BU, lambda force: BU.read(store, [], force))):
        CE.append(module.rec("readings.jsonl"), dict(list="old", content_file="x"))
        read(False)
        assert CE.read_rows(module.rec("readings.jsonl")) == [dict(list="old", content_file="x")]
        read(True)
        assert all(CE.read_rows(module.rec(n)) == [] for n in ("readings.jsonl", "lists.jsonl", "stated.jsonl"))


def test_the_census_fetch_ends_with_an_error_until_every_series_is_fetched(data_root, monkeypatch):
    """A run of the census's fetch that stops before every series of the universe is in `series.jsonl` (its time cap)
    ends with an error, so that the spine never stamps a partial census; a run of one stream answers for that stream's
    series, and a run bounded by `--limit` is a trial that is not checked."""
    import types
    from idtrack_reproducibility.experiments.survey import census as CE
    uni = [dict(accession=f"GSE{i}") for i in range(1, 7)]
    _jsonl(os.path.join(S.records_root(), "universe_2026-11-30.jsonl"), uni)
    monkeypatch.setattr(S, "Fetcher", lambda **kw: types.SimpleNamespace(client=types.SimpleNamespace(hosts={})))
    take = []

    def fetch(fetcher, universe, max_hours=None, limit=None, log=print, part=None):
        if part:
            universe = [u for u in universe if CE.part_of(u["accession"], part[1]) == part[0]]
        done = {r["accession"] for r in CE.read_rows(CE.rec("series.jsonl"))}
        todo = [u for u in CE.order(universe) if u["accession"] not in done][:take.pop(0)]
        for u in todo:
            CE.append(CE.rec("series.jsonl"), dict(accession=u["accession"], reach="none"))
        return len(todo)
    monkeypatch.setattr(CE, "step_fetch", fetch)
    take[:] = [2]
    assert CE.main(["fetch", "--max-hours", "1"]) != 0  # stopped by its cap: four series remain
    take[:] = [1]
    assert CE.main(["fetch", "--limit", "1"]) == 0  # a trial
    stream = [u["accession"] for u in uni if CE.part_of(u["accession"], 2) == 0]
    take[:] = [len(uni)]
    assert CE.main(["fetch", "--part", "0/2"]) == 0
    done = {r["accession"] for r in CE.read_rows(CE.rec("series.jsonl"))}
    assert set(stream) <= done
    if done != {u["accession"] for u in uni}:
        take[:] = [0]
        assert CE.main(["fetch"]) != 0
    take[:] = [len(uni)]
    assert CE.main(["fetch"]) == 0


def test_a_cbgenes_run_that_times_out_is_that_lists_error(monkeypatch):
    """cbGenes run on a list that outlasts its time limit gives that list an error row; it never stops the step."""
    import subprocess
    from idtrack_reproducibility.experiments.survey import guessers as GU

    def slow(cmd, **kw):
        raise subprocess.TimeoutExpired(cmd, kw.get("timeout"))
    monkeypatch.setattr(GU.subprocess, "run", slow)
    out = GU.cb_guess("list.txt", "homo_sapiens")
    assert set(out) == {"error"} and "TimeoutExpired" in out["error"]


def test_the_census_commands_name_no_version_of_their_own(data_root):
    """The analysis and the conversions take the label of IDTrack's version under test; neither has a default that
    names a version."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import conversions as CV
    for main, args in ((AN.main, ["--release-dates", "dates.json"]), (CV.main, ["plan"])):
        with pytest.raises(SystemExit) as e:
            main(args)
        assert e.value.code == 2  # the command line's error: --label is required
    assert "0.1." not in AN.__doc__ + CV.__doc__


def test_the_pilots_list_rows_hold_the_reading_without_its_ids_symbols_and_pairs(data_root):
    store = S.Store()
    store.put(dict(request_id="r1", endpoint="GSM1/a.tsv", http_status=200, error=None),
              b"ENSG00000000003\tTSPAN6\nENSG00000000005\tTNMD\n", "bin", {})
    F.write_jsonl(P.rec("pilot_series.jsonl"), [dict(accession="GSE1", organisms=["Homo sapiens"])])
    F.write_jsonl(P.rec("pilot_fetches.jsonl"), [dict(stored="GSM1/a.tsv", series="GSE1", where="GSM1", name="a.tsv",
                                                      status=200, error=None)])
    assert P.step_read(store) == (1, 1)
    [reading], [row] = F.read_jsonl(P.rec("readings.jsonl")), F.read_jsonl(P.rec("lists.jsonl"))
    assert reading["ids"] == ["ENSG00000000003", "ENSG00000000005"] and reading["symbols"] == ["TSPAN6", "TNMD"]
    assert not {"ids", "symbols", "pairs"} & set(row)
    assert row["name"] == "a.tsv" and row["n_ids_main"] == 2 and row["n_symbols_main"] == 2


def test_the_reader_keeps_each_rows_id_and_symbol():
    r = R.read_list(b"ENSG00000000003\tTSPAN6\nENSG00000000005\tTNMD\nENSG00000000003\tTSPAN6\n", "genes.tsv")
    assert r["pairs"] == {"homo_sapiens": [["ENSG00000000003", "TSPAN6"], ["ENSG00000000005", "TNMD"]]}


# ---------------------------------------------------------------------------------------------------------- analysis

def test_two_lists_compared_by_their_own_columns():
    from idtrack_reproducibility.experiments.survey import pairs as PA
    a = [("G1", "ADORA3"), ("G2", "TAF9"), ("G3", "RP11-34P13.7"), ("G4", "GONE")]
    b = [("G1", "TMIGD3"), ("G9", "ADORA3"), ("G2", "TAF9"), ("G8", "RP11-34P13.7")]
    c, ex = PA.compare(a, b)
    assert c["symbol_two_ids_swap_named"] == 1  # ADORA3: G1 in A, G9 in B, and G1 is in B as TMIGD3
    assert c["symbol_two_ids_other_placeholder"] == 1  # the clone name moved to G8; G3 is not in B
    assert c["by_id_lost_named"] == 1 and c["by_id_lost_placeholder"] == 1
    assert c["by_symbol_wrong_swap_named"] == 1 and c["by_symbol_wrong_other_placeholder"] == 1
    assert c["by_symbol_lost_named"] == 1  # GONE
    assert c["by_id_then_symbol_other_id_placeholder"] == 1 and c["by_id_then_symbol_lost_named"] == 1
    assert all(PA.placeholder(x) for x in ("AC012345.1", "RP11-34P13.7", "LOC106676409", "Gm12345", "0610005C13Rik",
                                           "ENSG00000000003"))
    assert not any(PA.placeholder(x) for x in ("TP53", "NKX2-1", "MIR1302-2HG", "Xkr4"))


def test_series_bands_and_mixtures():
    from idtrack_reproducibility.experiments.survey import analysis as AN
    d = [dict(series="S1", organism="o", content="a", ids_band=[83, 84], symbols_band=[84]),
         dict(series="S1", organism="o", content="a", ids_band=[83, 84], symbols_band=[84]),
         dict(series="S2", organism="o", content="b", ids_band=[83, 84]),
         dict(series="S2", organism="o", content="c", ids_band=[92, 93]),
         dict(series="S3", organism="o", content="d", ids_band=[80, 81, 82, 83]),
         dict(series="S3", organism="o", content="e", ids_band=[83, 84, 85])]
    assert AN.list_band(d[0]) == [84]
    sr = AN.series_releases(d)
    assert sr[("S1", "o")]["release"] == 84 and not sr[("S1", "o")]["mixed"] and sr[("S1", "o")]["band"] == [84, 84]
    # two bands that meet: the series' release is the newest of their intersection, its oldest beside it
    s3 = sr[("S3", "o")]
    assert not s3["mixed"] and (s3["release"], s3["release_oldest"]) == (83, 83) and AN.series_release(s3) == 83
    # two bands that do not meet: no release; the tables place it at the newest release of its lists' bands
    s2 = sr[("S2", "o")]
    assert s2["mixed"] and s2["release"] is None and s2["release_mixed"] == 93 and AN.series_release(s2) == 93
    assert s2["spread"] == 8 and s2["bands"] == [(83, 84), (92, 93)]
    # the class of GRCh37 by the newest release of the ids' band
    assert AN.grch37_frozen(dict(organism="homo_sapiens", ids_band=[74, 75]))
    assert not AN.grch37_frozen(dict(organism="homo_sapiens", ids_band=[75, 76]))
    w = AN.wilson(5, 10)
    assert w["share"] == 0.5 and w["lo"] < 0.5 < w["hi"]
    assert AN.DATE_NAME.match("1-Mar") and AN.DATE_NAME.match("Sep-2") and not AN.DATE_NAME.match("MARCH1")


def test_pairs_are_ordered_and_stratified_by_their_bands():
    from idtrack_reproducibility.experiments.survey import pairs as PA
    lists = [dict(key=k, organism="o", series={k}, band=band, shared=True)
             for k, band in (("a", (90, 92)), ("b", (92, 98)), ("c", (90, 92)), ("d", (100, 100)))]
    got = PA.sample_pairs(lists)
    drawn = {(st.split(":")[1], x["key"], y["key"]) for st, x, y in got}
    # a and c have equal bands: never ordered, never drawn
    assert not any({x, y} == {"a", "c"} for _, x, y in drawn)
    shared = {(x, y) for st, x, y in drawn if st == "shared"}
    assert shared == {("a", "b"), ("c", "b"), ("a", "d"), ("c", "d"), ("b", "d")}  # every pair, the older first
    expect = {("a", "b"): "0-0", ("c", "b"): "0-0", ("a", "d"): "5-9", ("c", "d"): "5-9", ("b", "d"): "1-4"}
    assert all(expect[(x, y)] == st for st, x, y in drawn if st != "shared")


def test_the_dating_by_overlap_uses_the_tables_alone():
    from idtrack_reproducibility.experiments.survey import overlap as OV
    # three releases: G1..G100 in all; G101..G150 only in the last two; G151..G160 only in the last
    masks = {f"G{i}": 0b111 for i in range(1, 101)}
    masks.update({f"G{i}": 0b110 for i in range(101, 151)})
    masks.update({f"G{i}": 0b100 for i in range(151, 161)})
    d = OV.date([f"G{i}" for i in range(1, 151)], masks, 3)  # a list of the middle release
    assert d["best"] == 1 and d["band"] == [1, 2] and list(d["counts"]) == [100, 150, 150] and d["found_any"] == 150
    d = OV.date([f"G{i}" for i in range(1, 161)], masks, 3)
    assert d["best"] == 2 and d["band"] == [2]  # ten genes of the last release tell it apart
    assert OV.significantly_fewer(10, 0) and not OV.significantly_fewer(3, 0) and not OV.significantly_fewer(2, 5)


def test_the_fold_is_the_salted_hash_of_the_series():
    from idtrack_reproducibility.experiments import fold as FO
    assert FO.fold("GSE163218") == "open" and FO.fold("GSE231636") == "sealed"


def test_a_range_file_stops_at_its_limit(tmp_path):
    blob = bytes(range(256)) * 40
    url = S.FTP + "samples/GSM5nnn/GSM5000/suppl/y.h5"
    f, sess = fetcher_with(tmp_path, {url: lambda u, rng: Resp(206, blob[int(rng.split("=")[1].split("-")[0]):
                                                                            int(rng.split("-")[-1]) + 1])})
    rf = RG.RangeFile(f, url, "y.h5", "GSM5000", len(blob), block=1000, limit=2000)
    assert rf.read(1500) == blob[:1500]
    with pytest.raises(OSError):
        rf.read(2000)


def test_a_compressed_file_that_is_not_a_tar_is_recorded(tmp_path):
    blob = gzip.compress(bytes(range(256)) * 8)
    url = S.FTP + "samples/GSM5nnn/GSM5000/suppl/GSM5000_x.tar.gz"
    f, _ = fetcher_with(tmp_path, {url: lambda u, rng: Resp(206, blob[int(rng.split("=")[1].split("-")[0]):
                                                                        int(rng.split("-")[-1]) + 1])})
    data, cost = RG.bundle_member(f, "GSM5000", url, "GSM5000_x.tar.gz", len(blob), lambda m: True, step=4096)
    assert data is None and cost["problem"] == "not a tar archive"


def test_the_census_streams_are_disjoint_and_cover_the_universe():
    from idtrack_reproducibility.experiments.survey import census as CE
    accs = [f"GSE{i}" for i in range(3000)]
    parts = [{a for a in accs if CE.part_of(a, 3) == i} for i in range(3)]
    assert set().union(*parts) == set(accs) and sum(len(p) for p in parts) == len(accs)
    assert all(800 < len(p) < 1200 for p in parts)


def test_a_refusal_pauses_the_fetcher(tmp_path):
    slept = []
    sess = Sess({URL: Resp(403, b"no")})
    client = K.Client(session_factory=lambda: sess, sleep=slept.append, hosts=S.HOSTS, group_of=S.group_of)
    f = S.Fetcher(store=S.Store(str(tmp_path / "raw")), client=client)
    r = f.get(URL, "GSE1000/x", "GSE1000")
    assert r["http_status"] == 403 and S.REFUSAL_PAUSE in slept


def test_a_name_made_unique_is_not_a_swap():
    from idtrack_reproducibility.experiments.survey import pairs as PA
    a = [("G1", "POLR2J3"), ("G2", "POLR2J3")]
    b = [("G1", "POLR2J3"), ("G2", "POLR2J3.1")]
    c, _ = PA.compare(a, b)
    assert c.get("symbol_two_ids_swap_named", 0) == 0 and c["symbol_two_ids_other_named"] == 1


# ---------------------------------------------------------------------------------------------------------- the fold

def _accessions():
    """Two open and three sealed series accessions (by the fold's own hash)."""
    from idtrack_reproducibility.experiments import fold as FO
    accs = [f"GSE{i}" for i in range(100000, 100100)]
    return [a for a in accs if FO.fold(a) == "open"][:3], [a for a in accs if FO.fold(a) == "sealed"][:3]


def _seen(monkeypatch, units):
    """The list of what was seen, made: `units` of the survey."""
    from idtrack_reproducibility.experiments import fold as FO
    monkeypatch.setattr(FO, "seen", lambda e, path=None: frozenset(units) if e == "survey" else frozenset())


def _jsonl(path, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r) + "\n")


def _census_datings(label, rows):
    """IDTrack's datings of the census made: each organism's rows in the file the step `census_dating` writes."""
    from idtrack_reproducibility.experiments.survey import census as CE
    for org in sorted({r["organism"] for r in rows}):
        _jsonl(os.path.join(CE.rec("datings"), label, f"{org}_0of1.jsonl"), [r for r in rows if r["organism"] == org])


def _stated(release, organism="homo_sapiens"):
    return dict(stated=True, releases={organism: {str(release): [dict(pattern="ensembl_release",
                                                                      text=f"Ensembl {release}", field="x")]}})


def test_the_pilots_validation_is_written_on_every_half_and_its_held_out_rows_lie_apart(data_root, monkeypatch):
    """IDTrack's dating of the lists and its validation against the stated releases: the open half in
    `summary.json`, the sealed half without the series seen and both in `summary_sealed.json`, each with its judged
    series and the series left out; the published file names no sealed series. The instrument's measures over both
    halves lie in `summary_dating.json`, the costs in `measures.json` alone."""
    from idtrack_reproducibility.experiments.survey import summary as SU
    (o1, o2, _), (s1, s2, s3) = _accessions()
    _seen(monkeypatch, [s3])
    rec = S.records_root()
    accs = [o1, o2, s1, s2, s3]
    _jsonl(os.path.join(rec, "universe_2026-11-30.jsonl"), [dict(accession=a, year=2020, suppfile=[]) for a in accs])
    _jsonl(os.path.join(rec, "pilot_series.jsonl"), [
        dict(accession=a, stratum="2020:homo_sapiens", stratum_size=10, stratum_drawn=5, reach="alone", year=2020,
             kinds=["list"], n_files=1, n_list_files=1, n_list_places=1, list_bytes_listed=1, bytes_listed=1,
             soft_bytes=1, seconds=1, listing="ok", lists_chosen=["x"], pdat="2020-05-01") for a in accs])
    stated = {o1: 98, o2: 90, s1: 98, s2: 90, s3: 98}
    _jsonl(os.path.join(rec, "stated.jsonl"), [dict(accession=a, **_stated(r)) for a, r in stated.items()])
    _jsonl(os.path.join(rec, "datings_homo_sapiens.jsonl"), [
        dict(list=f"L{a}", series=a, organism="homo_sapiens", content=f"c{a}", ids_band=[97, 98], ids_band_lo=97,
             ids_band_hi=98, ids_band_n=2, ids_n=10, ids_not_found=0, ids_counts={"97": 9, "98": 10}) for a in accs]
        + [dict(list=f"M{a}", series=a, organism="homo_sapiens", content=f"d{a}", ids_band=[90, 91], ids_band_lo=90,
                ids_band_hi=91, ids_band_n=2, ids_n=10, ids_not_found=0, ids_counts={"90": 10, "91": 10})
           for a in (o1, s1)])  # two series whose lists date to more than one release
    for name in ("pilot_fetches.jsonl", "lists.jsonl", "range_trials.jsonl"):
        _jsonl(os.path.join(rec, name), [])
    out = SU.main([])
    with open(os.path.join(rec, "summary.json")) as fh:
        published = json.load(fh)
    with open(os.path.join(rec, "summary_sealed.json")) as fh:
        sealed = json.load(fh)
    v = published["validation"]
    assert (v["half"], v["judged_units"], v["units_left_out"]) == ("open", 2, 0)
    assert v["of"]["ids"] == 3 and v["held"]["ids"] == 1 and {d["series"] for d in v["disagreements"]} == {o1, o2}
    assert out["validation"]["judged_units"] == 2 and "validation_both" not in published
    assert not any(a in json.dumps(published["validation"]) for a in (s1, s2, s3))
    assert set(sealed) == {"validation", "validation_both", "dating", "dating_both",
                           "dating_within_series_disagreeing"}
    sv, bv = sealed["validation"], sealed["validation_both"]
    assert (sv["half"], sv["judged_units"], sv["units_left_out"]) == ("sealed", 2, 1)
    assert sv["of"]["ids"] == 3 and sv["held"]["ids"] == 1 and s3 not in json.dumps(sv)
    assert (bv["half"], bv["judged_units"], bv["units_left_out"], bv["of"]["ids"]) == ("both", 4, 1, 6)
    # IDTrack's dating of the lists by halves
    d, sd, bd = published["dating"], sealed["dating"], sealed["dating_both"]
    assert (d["half"], d["judged_units"], d["ids"]["dated"], d["dated_series"], d["dated_and_stated"]) == (
        "open", 2, 3, 2, 2)
    assert (sd["half"], sd["units_left_out"], sd["ids"]["dated"], sd["dated_series"]) == ("sealed", 1, 3, 2)
    assert (bd["half"], bd["ids"]["dated"], bd["dated_series"]) == ("both", 6, 4)
    assert "within_series" not in d and "newest" not in d["ids"] and "dated_series" not in published["stated"]
    # the series whose lists date to more than one release, listed with IDTrack's bands: a sealed series lies in the
    # sealed file; the count stays over both halves, in the instrument's file
    with open(os.path.join(rec, "summary_dating.json")) as fh:
        instrument = json.load(fh)["dating"]
    within = instrument["within_series"]
    assert within["series"] == 2 and [d["series"] for d in within["disagreeing"]] == [o1]
    assert instrument["ids"]["newest"] == {"91": 2, "98": 5}
    assert [d["series"] for d in sealed["dating_within_series_disagreeing"]] == [s1]
    assert s1 not in json.dumps(published) and s1 not in json.dumps(instrument)
    # no time of a step in a published file: the costs lie in measures.json
    assert "seconds" not in json.dumps(published) + json.dumps(instrument) and "projection" not in published
    with open(os.path.join(rec, "measures.json")) as fh:
        measures = json.load(fh)
    assert {"per_series", "fetches", "reader", "dating", "range_trials", "projection"} <= set(measures)
    # IDTrack's dating of each list, by its series' half
    pub = _read_jsonl(os.path.join(rec, "series_datings_homo_sapiens.jsonl"))
    twin = _read_jsonl(os.path.join(rec, "series_datings_homo_sapiens_sealed.jsonl"))
    assert {r["series"] for r in pub} == {o1, o2} and {r["series"] for r in twin} == {s1, s2, s3}


def test_idtracks_dating_of_each_pilot_list_is_published_by_its_series_half(data_root, monkeypatch):
    """IDTrack's dating of each list is an answer per unit: the lists of the series not held out lie in the published
    `series_datings_<organism>.jsonl`, those of the series held out (a sealed series; every series of an organism on
    which nothing was developed) in its sealed twin, both without the seconds of an inference; the dating step's own
    file of both halves is declared sealed, the published file is in `PUBLISH` and the twin in `SEALED`."""
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.survey import steps as SS
    from idtrack_reproducibility.experiments.survey import summary as SU
    (o1, o2, _), (s1, _, _) = _accessions()
    undeveloped = "sus_scrofa"  # made an organism on which nothing was developed
    monkeypatch.setattr(FO, "developed_on", lambda organism: organism != undeveloped)
    row = lambda a, o, n: dict(list=f"{a}/{n}", series=a, organism=o, ids_band=[97, 98], ids_seconds=1.5,  # noqa
                               symbols_seconds=0.5, ids_counts={"97": 9})
    rows = [row(o1, "homo_sapiens", "a"), row(s1, "homo_sapiens", "b"), row(o2, "homo_sapiens", "c"),
            row(o1, "homo_sapiens", "d"), row(o2, undeveloped, "e")]
    os.makedirs(S.records_root(), exist_ok=True)
    SU.write_series_datings(rows, ["homo_sapiens", undeveloped])
    read = lambda name: _read_jsonl(os.path.join(S.records_root(), name))  # noqa: E731
    pub, twin = read("series_datings_homo_sapiens.jsonl"), read("series_datings_homo_sapiens_sealed.jsonl")
    assert [r["list"] for r in pub] == [f"{o1}/a", f"{o2}/c", f"{o1}/d"] and [r["list"] for r in twin] == [f"{s1}/b"]
    assert not any(k.endswith("_seconds") for r in pub + twin for k in r)
    assert read(f"series_datings_{undeveloped}.jsonl") == []
    assert len(read(f"series_datings_{undeveloped}_sealed.jsonl")) == 1
    assert "records/datings_{organism}.jsonl" in SS.SEALED
    for o in SS.DATED:
        assert f"records/series_datings_{o}.jsonl" in SS.PUBLISH
        assert f"records/series_datings_{o}_sealed.jsonl" in SS.SEALED
        assert f"records/series_datings_{o}_sealed.jsonl" not in SS.PUBLISH


def _read_jsonl(path):
    with open(path) as fh:
        return [json.loads(line) for line in fh if line.strip()]


class _Codes:
    """A conversion table made: per release the answer of each string."""

    def __init__(self, answers):
        import numpy as np
        self.strings = sorted({s for col in answers.values() for s in col})
        self.index = {v: k for k, v in enumerate(self.strings)}
        self.answers, codes, self.cols = [], {}, {}
        for r, col in answers.items():
            c = []
            for v in self.strings:
                a = col.get(v)
                if a not in codes:
                    codes[a] = len(self.answers)
                    self.answers.append(a)
                c.append(codes[a])
            self.cols[r] = np.array(c, dtype=np.int32)

    def __contains__(self, r):
        return r in self.cols

    def idx(self, values):
        import numpy as np
        return np.array([self.index[v] for v in values if v in self.index], dtype=np.int64)

    def col(self, r):
        return self.cols[r]

    def answer(self, r, i):
        return self.answers[self.cols[r][i]]


def _census_made(data_root, monkeypatch):
    """A census made for its analysis: six series (three open, one of an organism on which nothing was developed;
    three sealed, one of them seen), one whole list each dated by overlap and by IDTrack, genevintage's answers, the
    contents and the conversion tables: (label, the release dates' file, (open, sealed) accessions)."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import census as CE
    (o1, o2, o3), (s1, s2, s3) = _accessions()
    _seen(monkeypatch, [s3])
    orgs = {o1: "homo_sapiens", o2: "homo_sapiens", o3: "danio_rerio", s1: "homo_sapiens", s2: "homo_sapiens",
            s3: "homo_sapiens"}
    stated = {o1: 98, o2: 90, o3: 98, s1: 98, s2: 90, s3: 98}
    label = "idtrack-9.9.9"
    _jsonl(os.path.join(S.records_root(), "universe_2026-11-30.jsonl"), [dict(accession=a) for a in orgs])
    _jsonl(CE.rec("series.jsonl"), [dict(accession=a, pdat="2025-03-01", reach="alone") for a in orgs])
    _jsonl(CE.rec("stated.jsonl"), [dict(accession=a, **_stated(r, orgs[a])) for a, r in stated.items()])
    _jsonl(CE.rec("lists.jsonl"), [dict(list=f"L{a}", series=a, form="ensembl") for a in orgs])
    _jsonl(CE.rec("fetches.jsonl"), [])
    _jsonl(CE.rec("readings.jsonl"), [dict(list=f"L{a}", series=a, where=a, organism=o, content_file=f"c{a}")
                                      for a, o in orgs.items()])
    _jsonl(CE.rec("overlap.jsonl"), [dict(content=f"c{a}", organism=o, ids_band=[97, 98], ids_n=3,
                                          ids_coding_share=1.0, ids_counts={"97": 3, "98": 3}, ids_found_any=3)
                                     for a, o in orgs.items()])
    _census_datings(label, [
        dict(list=f"L{a}", series=a, organism=o, content=f"c{a}", ids_band=[97, 98], ids_band_lo=97, ids_band_hi=98,
             ids_n=3, ids_counts={"97": 3, "98": 3}) for a, o in orgs.items()])
    _jsonl(CE.rec("guessers.jsonl"), [dict(content=f"c{a}", organism=o, genevintage=dict(ensembl=98, tie_ensembl=[98]))
                                      for a, o in orgs.items()])
    dates = data_root / "release_dates.json"
    dates.write_text(json.dumps({"releases": [dict(release=r, year=2019, month=r - 90) for r in (97, 98)]}))
    doc = dict(ids=["G1", "G2", "G3"], symbols=["A", "1-Mar", "C"], pairs=[["G1", "A"], ["G2", "1-Mar"], ["G3", "C"]])
    monkeypatch.setattr(AN, "content", lambda sha: doc)
    codes = _Codes({97: dict(G1="G1#", G2="G2#", G3="G3#", A="G1#", C="G2#"),
                    98: dict(G1="G1#", G2="G9#", G3="G3#", A="G1#", C="G2#"),
                    "none": dict(G1="G1#", G2="G9#", G3="G3#", A="G1#", C="G2#")})
    monkeypatch.setattr(AN, "tables", lambda lab, org: codes)
    return label, dates, ((o1, o2, o3), (s1, s2, s3))


def test_every_file_the_census_analysis_writes_is_declared(data_root, monkeypatch):
    """The analysis run with every part writes no file its step does not declare, so that its stamp and the exercises
    see each one."""
    import fnmatch
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import steps as SS
    label, dates, _ = _census_made(data_root, monkeypatch)

    def files():
        root = S.records_root()
        return {os.path.relpath(os.path.join(d, f), os.path.dirname(root)) for d, _, fs in os.walk(root) for f in fs}
    before = files()
    AN.main(["--label", label, "--release-dates", str(dates)])
    written = files() - before
    step = next(s for s in SS.STEPS if s.name == "census_analysis")
    writes = [w.replace("{label}", label[len("idtrack-"):]) for w in step.writes]
    assert {"records/census/guessers_compared.jsonl", "records/census/pairs_compared.jsonl",
            "records/census/reading_300_all.tsv", "records/census/pairs_homo_sapiens.parquet"} <= written
    assert not [f for f in written if not any(fnmatch.fnmatch(f, w) for w in writes)]
    # no file it writes names a path of the machine that made it: a file among them is published
    from idtrack_reproducibility.experiments import spine
    top = os.path.dirname(S.records_root())
    assert not {f: spine.absolute_paths(os.path.join(top, f))[:1] for f in written
                if not f.endswith(".parquet") and spine.absolute_paths(os.path.join(top, f))}


def test_the_guessers_are_compared_on_common_lists_and_over_every_stated_list(data_root, monkeypatch):
    """Each route's rates are over the lists it answered (its own denominator, named); beside them, per organism and
    half, each pair of routes (and every route together) is scored on the stated lists all of them answered, and each
    route over every stated list of an organism it supports, a list it did not answer counted as not held (cbGenes
    supports human and mouse alone). IDTrack's route is in the published file on the open half alone."""
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import census as CE
    _seen(monkeypatch, [])
    accs = [f"GSE{i}" for i in range(200000, 200100)]
    o = [a for a in accs if FO.fold(a) == "open"][:4]
    s1 = next(a for a in accs if FO.fold(a) == "sealed")
    lists = [(o[0], "homo_sapiens"), (o[1], "homo_sapiens"), (o[2], "homo_sapiens"), (o[3], "sus_scrofa"),
             (s1, "homo_sapiens")]
    ov = [dict(list=f"L{a}", series=a, organism=g, content=f"c{a}", ids_band=[97, 98]) for a, g in lists]
    idt = [dict(d) for d in ov]
    stated_by = {a: _stated(98, g) for a, g in lists}
    gv = dict(ensembl=98, tie_ensembl=[98])
    _jsonl(CE.rec("guessers.jsonl"), [
        dict(content=f"c{o[0]}", organism="homo_sapiens", genevintage=gv, cbgenes_ids=dict(ensembl=98)),
        dict(content=f"c{o[1]}", organism="homo_sapiens", genevintage=gv, cbgenes_ids=dict(error="TimeoutExpired")),
        dict(content=f"c{o[2]}", organism="homo_sapiens", genevintage=gv),
        dict(content=f"c{o[3]}", organism="sus_scrofa", genevintage=dict(ensembl=90, tie_ensembl=[90])),
        dict(content=f"c{s1}", organism="homo_sapiens", genevintage=gv, cbgenes_ids=dict(ensembl=98))])
    published, sealed = AN.part_guessers(ov, idt, stated_by)
    cb = published["guessers"]["cbgenes_ids"]
    assert cb["stated_in_answer_set"]["n"] == 2 and cb["denominator"]  # its own: the lists it answered
    common = published["guessers_common_by_half"]["open"]["by_organism"]
    human, pig = common["homo_sapiens"], common["sus_scrofa"]
    assert human["stated_lists"] == 3 and pig["stated_lists"] == 1
    every = human["every_stated"]
    kn = lambda x: (x["stated_in_answer_set"]["k"], x["stated_in_answer_set"]["n"])  # noqa: E731
    assert kn(every["cbgenes_ids"]) == (1, 3) and kn(every["genevintage"]) == (3, 3)
    assert kn(every["cbgenes_symbols"]) == (0, 3) and every["cbgenes_symbols"]["answered"] == 0
    assert "cbgenes_ids" not in pig["every_stated"] and kn(pig["every_stated"]["genevintage"]) == (0, 1)
    pair = human["common"]["genevintage|cbgenes_ids"]
    assert pair["lists"] == 1 and pair["cbgenes_ids"]["stated_in_answer_set"]["k"] == 1
    assert pair["genevintage"]["stated_in_answer_set"]["n"] == 1
    assert human["common"]["all"]["lists"] == 0  # no list that every route supporting human answered
    assert "idtrack" not in json.dumps(published["guessers_common_by_half"])
    with_idtrack = published["guessers_common_idtrack_open"]["by_organism"]["homo_sapiens"]
    assert with_idtrack["every_stated"]["idtrack"]["stated_in_answer_set"]["k"] == 3
    assert with_idtrack["common"]["genevintage|idtrack"]["lists"] == 3
    assert published["guessers_common_idtrack_open"]["judged_units"] == 4
    assert s1 not in json.dumps({k: v for k, v in published.items() if "idtrack" in k})
    hidden = sealed["guessers_common_by_half"]["sealed"]["by_organism"]["homo_sapiens"]
    assert hidden["every_stated"]["idtrack"]["stated_in_answer_set"]["n"] == 1
    assert AN.part_guessers.__doc__.count("denominator") >= 3


def test_the_census_judges_idtracks_dating_on_every_half_and_writes_the_held_out_halves_apart(data_root, monkeypatch):
    """Every part of the census's analysis that judges IDTrack's dating or answers is written for the open half, the
    sealed half without the series seen, and both, each with its judged series and the series left out; the open half
    is published, the sealed half and both (and the open half of an organism on which nothing was developed) lie in
    `analysis_<label>_sealed.json`; IDTrack's answers on those halves are in no published file."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import census as CE
    label, dates, ((o1, o2, o3), (s1, s2, s3)) = _census_made(data_root, monkeypatch)
    AN.main(["--label", label, "--release-dates", str(dates),
             "--parts", "validation,guessers,band_cost,year_reading,flags"])
    with open(CE.rec(f"analysis_{label}.json")) as fh:
        published = json.load(fh)
    with open(CE.rec(f"analysis_{label}_sealed.json")) as fh:
        sealed = json.load(fh)
    parts = ("validation_idtrack", "band_cost_idtrack", "year_reading", "flags")
    judged = [a for a in (o1, o2, s1, s2, o3) if AN.learning_half(a) == 1]  # the reading by year judges these
    assert published["year_reading_open"]["judged_units"] == len([a for a in judged if a in (o1, o2)])
    assert sealed["year_reading_both"]["judged_units"] == len(judged)
    # of the two open series, one learns the year's release and the other is judged on it
    assert sorted(AN.learning_half(a) for a in (o1, o2)) == [0, 1]
    assert published["year_reading_open"]["ids"]["lists"] == 1
    assert published["year_reading_open"]["ids"]["today"]["median"] == 1.0
    for part in parts[:2] + parts[3:]:
        assert published[f"{part}_open"]["half"] == "open" and published[f"{part}_open"]["judged_units"] == 2
        assert not any(f"{part}_{h}" in published for h in ("sealed", "both"))
        assert sealed[f"{part}_sealed"]["judged_units"] == 2 and sealed[f"{part}_sealed"]["units_left_out"] == 1
        assert sealed[f"{part}_both"]["judged_units"] == 5 and sealed[f"{part}_both"]["units_left_out"] == 1
        assert sealed[f"{part}_open"]["judged_units"] == 1  # the organism on which nothing was developed
    v = published["validation_idtrack_open"]
    assert v["scored"] == 2 and v["lists_held"]["k"] == 1 and v["disagreements"][0]["series"] == o2
    assert sealed["validation_idtrack_sealed"]["scored"] == 2 and sealed["validation_idtrack_both"]["scored"] == 5
    assert published["band_cost_idtrack_open"]["ids"]["lists"] == 2
    assert published["band_cost_idtrack_open"]["ids"]["share"]["median"] == pytest.approx(1 / 3)
    assert sealed["band_cost_idtrack_both"]["ids"]["lists"] == 5
    assert published["flags_open"]["date_shaped_names"]["rows_fired"] == 2
    assert sealed["flags_both"]["date_shaped_names"]["rows_fired"] == 5
    # the dating by overlap holds no answer of IDTrack: published on every half, on the same series
    for h, n in (("open", 3), ("sealed", 2), ("both", 5)):
        assert published[f"validation_overlap_{h}"]["judged_units"] == n
    # the guessers: IDTrack's route on the open half alone in the published file
    by_half = published["guessers_by_half"]
    assert "idtrack" in by_half["open"] and "genevintage" in by_half["sealed"]
    assert not any("idtrack" in by_half[h] for h in ("sealed", "both"))
    assert by_half["open"]["idtrack"]["series"] == 2 and published["guessers"]["idtrack_open"]["lists"] == 2
    assert sealed["guessers_by_half"]["sealed"]["idtrack"]["series"] == 2
    assert sealed["guessers_by_half"]["both"]["idtrack"]["series"] == 5
    shown = CE.read_rows(CE.rec("guessers_compared.jsonl"))
    apart = CE.read_rows(CE.rec("guessers_compared_sealed.jsonl"))
    assert {r["series"] for r in shown if "idtrack" in r["answers"]} == {o1, o2}
    assert {r["series"] for r in apart} == {o3, s1, s2, s3} and all("idtrack" in r["answers"] for r in apart)
    assert len(shown) == 6
    # no sealed series in a published part of IDTrack's
    text = json.dumps({k: v for k, v in published.items() if k.startswith(parts) or k.startswith("guessers")})
    assert not any(a in text for a in (s1, s2, s3, o3))


def test_a_series_listed_with_idtracks_band_lies_in_the_sealed_file_when_it_is_held_out(monkeypatch):
    """A series' band is IDTrack's answer on that unit: the row of a series held out lies in the sealed file whether
    or not it states a release, and so does every row of an organism on which nothing was developed."""
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.survey import halves as H
    monkeypatch.setattr(FO, "developed_on", lambda organism: organism != "sus_scrofa")
    (o1, _, _), (s1, s2, _) = _accessions()
    rows_ = [dict(series=a, organism=o, band=[97, 98]) for a, o in
             ((o1, "homo_sapiens"), (s1, "homo_sapiens"), (s2, "homo_sapiens"), (o1, "sus_scrofa"))]
    shown, apart = H.listed(rows_)
    assert [(r["series"], r["organism"]) for r in shown] == [(o1, "homo_sapiens")]
    assert [(r["series"], r["organism"]) for r in apart] == [(s1, "homo_sapiens"), (s2, "homo_sapiens"),
                                                              (o1, "sus_scrofa")]


def test_no_published_row_gives_idtracks_band_for_a_held_out_series(data_root, monkeypatch):
    """The census's table that lists IDTrack's dating series by series (the mixed series by IDTrack's dating)
    publishes no row of a series held out, whether or not it states a release: a series' band is IDTrack's answer on
    that unit, so it lies in the sealed file; every count stays published. The first figure's table lists every series
    dated by overlap and leaves IDTrack's release empty for a series held out, whose whole row lies in its twin."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import census as CE
    (o1, _, _), (s1, s2, _) = _accessions()
    stated = {o1: _stated(98), s1: _stated(98), s2: dict(stated=False, releases={})}
    label = "idtrack-9.9.9"
    _jsonl(os.path.join(S.records_root(), "universe_2026-11-30.jsonl"), [dict(accession=a) for a in stated])
    _jsonl(CE.rec("series.jsonl"), [dict(accession=a, pdat="2025-03-01", reach="alone", every_sample=True)
                                    for a in stated])
    _jsonl(CE.rec("stated.jsonl"), [dict(accession=a, **st) for a, st in stated.items()])
    lists_ = [(a, k, band) for a in stated for k, band in (("L", [97, 98]), ("M", [90, 91]))]
    _jsonl(CE.rec("lists.jsonl"), [dict(list=f"{k}{a}", series=a, form="ensembl") for a, k, _ in lists_])
    _jsonl(CE.rec("fetches.jsonl"), [])
    _jsonl(CE.rec("readings.jsonl"), [dict(list=f"{k}{a}", series=a, where=a, organism="homo_sapiens",
                                           content_file=f"{k}{a}") for a, k, _ in lists_])
    _jsonl(CE.rec("overlap.jsonl"), [dict(content=f"{k}{a}", organism="homo_sapiens", ids_band=band, ids_n=3,
                                          ids_coding_share=1.0, ids_counts={str(r): 3 for r in band}, ids_found_any=3)
                                     for a, k, band in lists_])
    _census_datings(label, [
        dict(list=f"{k}{a}", series=a, organism="homo_sapiens", content=f"{k}{a}", ids_band=band, ids_band_lo=band[0],
             ids_band_hi=band[-1], ids_n=3, ids_counts={str(r): 3 for r in band}) for a, k, band in lists_])
    dates = data_root / "release_dates.json"
    dates.write_text(json.dumps({"releases": [dict(release=r, year=2019, month=1) for r in (90, 91, 97, 98)]}))
    monkeypatch.setattr(AN, "content", lambda sha: dict(ids=["G1", "G2", "G3"], symbols=["A", "B", "C"]))
    AN.main(["--label", label, "--release-dates", str(dates), "--parts", "mixtures,figure"])
    with open(CE.rec(f"analysis_{label}.json")) as fh:
        published = json.load(fh)
    with open(CE.rec(f"analysis_{label}_sealed.json")) as fh:
        sealed = json.load(fh)
    with open(CE.rec(f"dating_{label}.json")) as fh:
        instrument = json.load(fh)
    assert "mixtures_idtrack" not in published
    for name in ("all", "every_sample"):
        m = instrument["mixtures_idtrack"][name]
        assert m["series"] == 3 and m["mixed"]["k"] == 3  # the counts stay over both halves
        assert {r["series"] for r in m["mixed_series"]} == {o1}
        assert {r["series"] for r in sealed["mixtures_idtrack"][name]["mixed_series"]} == {s1, s2}
        assert {r["series"] for r in published["mixtures"][name]["mixed_series"]} == {o1, s1, s2}  # by overlap
    with open(CE.rec("figure1_series.tsv")) as fh:
        shown = {r["series"]: r for r in csv.DictReader(fh, delimiter="\t")}
    with open(CE.rec("figure1_series_sealed.tsv")) as fh:
        apart = {r["series"]: r for r in csv.DictReader(fh, delimiter="\t")}
    assert set(shown) == {o1, s1, s2} and set(apart) == {s1, s2}
    assert shown[s1]["release_idtrack"] == shown[s2]["release_idtrack"] == ""
    assert shown[s1]["release_mixed"] == apart[s1]["release_idtrack"] == apart[s2]["release_idtrack"] == "98"
    assert shown[o1]["release_idtrack"] == "98"
    # what would be published gives no band of IDTrack's for a held-out series
    text = json.dumps({k: v for k, v in published.items() if "idtrack" in k}) + json.dumps(instrument)
    assert s1 not in text and s2 not in text


def test_the_instance_is_a_case_of_the_open_half_and_its_reading_by_name_is_judged_there(monkeypatch):
    """The instance is a case, of the open half by its nature: IDTrack's reading of its lists is judged on the rows
    and pairs whose gene ids are of the open half; no row of the sealed half or of both is written."""
    from idtrack_reproducibility.experiments.survey import instance as IN
    from idtrack_reproducibility.experiments import fold as FO
    ids = [f"ENSG{i:011d}" for i in range(1, 60)]
    o = [i for i in ids if FO.fold(i) == "open"][:2]
    s = [i for i in ids if FO.fold(i) == "sealed"][:2]
    a = dict(feats=[(o[0], "A"), (o[1], "B"), (s[0], "C"), (s[1], "D")])
    b = dict(feats=[(o[0], "A"), (o[1], "B2"), (s[0], "C"), (s[1], "D2")])
    b["name_of"] = {i: n for i, n in b["feats"]}
    by = {n: frozenset([i]) for i, n in a["feats"]}
    ans = [dict(by=by), dict(by=dict(by, B2=frozenset([o[1]]), D2=frozenset([s[1]])))]
    top = [[dict(name="B", one_gene_two_names=True, other_names=["B2"], ids=[[o[1]], [o[1]]], folds=["open"]),
            dict(name="D", one_gene_two_names=True, other_names=["D2"], ids=[[s[1]], [s[1]]], folds=["sealed"])]]
    out = IN.judge([a, b], ans, top)
    assert out["half"] == "open" and out["judged_units"] == 2 and out["rows_older_to_newer"] == {"meet_same_gene": 2}
    assert (out["pairs_one_gene_two_names"], out["pairs_read_as_one_gene"]) == (1, 1)
    assert [p["name"] for p in out["pairs_read"]] == ["B"]
    assert not any(x in json.dumps(out) for x in s) and "D" not in [p["name"] for p in out["pairs_read"]]


def test_a_fetch_step_that_appends_to_a_log_of_fetches_declares_it():
    """A frame's fetch (its module's command `fetch`) appends each request's row to its folder's `fetches.jsonl` and
    marks the unit done in a record beside it (`census.fetch_rows`): the log is an output the step resumes from and
    appends to, so each such step declares it beside the record, and whatever runs the step meets it as its output."""
    import importlib
    import inspect

    from idtrack_reproducibility.experiments.survey import steps as SS

    seen = 0
    for step in SS.STEPS:
        mod = importlib.import_module("idtrack_reproducibility.experiments.survey" + step.module)
        if step.args[:1] != ("fetch",) or 'rec("fetches.jsonl")' not in inspect.getsource(mod):
            continue
        folder = os.path.dirname(step.writes[0])
        assert f"{folder}/fetches.jsonl" in step.writes, (step.name, step.writes)
        seen += 1
    assert seen >= 3


def test_the_partial_part_counts_the_lists_within_two_releases_and_the_wide_ones():
    """Beside the count of every width, each class of lists says how many date to within two releases (one or two
    wide, a share of its lists with a band) and how many are wide, with the width that counts as wide (`WIDE`)."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    widths = [1, 1, 2, 3, AN.WIDE - 1, AN.WIDE, AN.WIDE + 4]
    ov = [dict(list=f"L{i}", series=f"GSE{i}", organism="homo_sapiens", content=f"c{i}", ids_n=20000,
               ids_band=list(range(90, 90 + w)), ids_coding_share=0.95) for i, w in enumerate(widths)]
    ov.append(dict(list="P", series="GSE99", organism="homo_sapiens", content="cP", ids_n=500,
                   ids_band=[100, 101], ids_coding_share=0.2))
    out = AN.part_partial(ov, {})
    whole = out["whole"]
    assert whole["lists"] == 7 and sum(whole["width_counts"].values()) == 7
    assert (whole["within_two"]["k"], whole["within_two"]["n"]) == (3, 7)
    assert whole["wide"] == {"from": AN.WIDE, "lists": 2}
    partial = out["partial_or_filtered"]
    assert (partial["within_two"]["k"], partial["within_two"]["n"]) == (1, 1) and partial["wide"]["lists"] == 0


def test_the_age_at_submission_grows_by_a_seeded_slope_over_the_year_of_deposit(monkeypatch):
    """`growth_by_year`: the least-squares slope of each year's median age at submission over the year of deposit,
    each year weighted by its series, in months a year, with a seeded bootstrap interval over series; over every
    series and on every half of the fold, as the ages."""
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.survey import analysis as AN
    _seen(monkeypatch, [])
    rdates = {90: (2015, 1)}
    srel, series_by, stated_by = {}, {}, {}
    accs = iter(f"GSE{i}" for i in range(300000, 300100))
    for year in range(2016, 2021):
        for month in (1, 2, 3):  # ages 12 * (year - 2015) + 0, 1 and 2 months: the median grows by 12 a year
            acc = next(accs)
            srel[(acc, "homo_sapiens")] = dict(band=[89, 90], release=90, release_oldest=89, mixed=False,
                                               release_mixed=None)
            series_by[acc] = dict(pdat=f"{year}-06-01")
            stated_by[acc] = dict(dates=dict(submitted=f"{year}-{month:02d}-01"))
    out, _ = AN.part_age(srel, series_by, stated_by, rdates, None)
    g = out["growth_by_year"]
    assert g["slope"] == 12.0 and g["lo"] <= 12.0 <= g["hi"]
    assert (g["series"], g["years"]) == (15, 5) and g["age"] == "to_submission"
    assert AN.part_age(srel, series_by, stated_by, rdates, None)[0]["growth_by_year"] == g  # seeded
    halves = {h: out[f"growth_by_year_{h}"] for h in ("open", "sealed", "both")}
    n_open = sum(1 for acc, _ in srel if FO.fold(acc) == "open")
    assert halves["open"]["series"] == n_open and halves["both"]["series"] == 15
    assert halves["open"]["judged_units"] == n_open and halves["sealed"]["units_left_out"] == 0


def test_the_guessers_are_pooled_over_the_organisms_every_route_of_a_group_supports(data_root, monkeypatch):
    """`all_organisms` pools the organisms: each group of routes on the stated lists of every organism that all of
    its routes support and that each of them answered; each route over every stated list of the organisms it
    supports. The published halves hold no route of IDTrack's; IDTrack's pooled entry is on the open half alone."""
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import census as CE
    _seen(monkeypatch, [])
    accs = [f"GSE{i}" for i in range(200000, 200100)]
    o = [a for a in accs if FO.fold(a) == "open"][:3]
    lists = [(o[0], "homo_sapiens"), (o[1], "mus_musculus"), (o[2], "sus_scrofa")]
    ov = [dict(list=f"L{a}", series=a, organism=g, content=f"c{a}", ids_band=[97, 98]) for a, g in lists]
    stated_by = {a: _stated(98, g) for a, g in lists}
    gv = dict(ensembl=98, tie_ensembl=[98])
    both = dict(ensembl=98)
    _jsonl(CE.rec("guessers.jsonl"), [
        dict(content=f"c{o[0]}", organism="homo_sapiens", genevintage=gv, cbgenes_ids=both, cbgenes_symbols=both),
        dict(content=f"c{o[1]}", organism="mus_musculus", genevintage=gv, cbgenes_ids=both, cbgenes_symbols=both),
        dict(content=f"c{o[2]}", organism="sus_scrofa", genevintage=gv)])
    published, sealed = AN.part_guessers(ov, [dict(d) for d in ov], stated_by)
    pooled = published["guessers_common_by_half"]["both"]["all_organisms"]
    kn = lambda x: (x["stated_in_answer_set"]["k"], x["stated_in_answer_set"]["n"])  # noqa: E731
    assert pooled["stated_lists"] == 3
    assert pooled["common"]["all"]["routes"] == ["genevintage", "cbgenes_ids", "cbgenes_symbols", "overlap"]
    assert pooled["common"]["all"]["organisms"] == ["homo_sapiens", "mus_musculus"]
    assert kn(pooled["common"]["all"]["genevintage"]) == (2, 2)
    assert pooled["common"]["genevintage|overlap"]["lists"] == 3
    assert pooled["common"]["genevintage|cbgenes_ids"]["lists"] == 2
    assert kn(pooled["every_stated"]["cbgenes_ids"]) == (2, 2) and kn(pooled["every_stated"]["genevintage"]) == (3, 3)
    assert "idtrack" not in json.dumps(published["guessers_common_by_half"])
    mine = published["guessers_common_idtrack_open"]["all_organisms"]
    assert mine["common"]["genevintage|idtrack"]["lists"] == 3 and "idtrack" in mine["common"]["all"]["routes"]
    assert "all_organisms" in sealed["guessers_common_by_half"]["both"]


def _checks(units, lists, held_units, cls="grch38"):
    """Validation checks made: `units` series of `lists` lists each, every list of a series in `held_units` held."""
    out = []
    for u in range(units):
        for i in range(lists):
            out.append(dict(list=f"L{u}_{i}", series=f"GSE{u}", organism="homo_sapiens", stated=98, cls=cls,
                            fold="open", reference="release:98", patterns=["ensembl_release"],
                            by_kind={"ids": dict(held=u in held_units, width=2)}, length="1k-10k",
                            held=u in held_units, band_lo=97, band_hi=98, band_n=2, texts=[], fields=[], counts={}))
    return out


def test_the_share_of_lists_held_has_its_interval_by_a_bootstrap_over_series():
    """A list is not the fold's unit: `lists_held` keeps its estimate and counts over lists, and its interval is the
    bootstrap over series (a series' lists resampled together, seeded), with the series counted beside it. Lists that
    cluster in their series give an interval wider than Wilson's over lists; one list a series stays close to it; the
    same seed gives the same interval. A share over a series' stated releases keeps its counts."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    clustered = AN.validation_summary(_checks(10, 10, set(range(5))))
    lh = clustered["lists_held"]
    w = AN.wilson(50, 100)
    assert (lh["k"], lh["n"], lh["share"], lh["series"]) == (50, 100, 0.5, 10)
    assert lh["lo"] < w["lo"] - 0.05 and lh["hi"] > w["hi"] + 0.05
    assert clustered["grch38"]["lists_held"]["lo"] == lh["lo"] and clustered["grch38"]["lists_held"]["series"] == 10
    sa = clustered["series_all_held"]
    assert (sa["k"], sa["n"], sa["share"], sa["series"]) == (5, 10, 0.5, 10)
    assert AN.validation_summary(_checks(10, 10, set(range(5))))["lists_held"] == lh  # seeded
    single = AN.validation_summary(_checks(100, 1, set(range(50))))["lists_held"]
    assert abs(single["lo"] - w["lo"]) < 0.03 and abs(single["hi"] - w["hi"]) < 0.03 and single["series"] == 100


def test_the_lists_held_within_two_releases_stand_beside_the_lists_held():
    """`lists_held_within`: the share of the lists whose band holds the stated release and is at most `WITHIN`
    releases wide, beside `lists_held` at the top, per class, kind, reference and length, with the same bootstrap over
    series. A wide band that holds counts in `lists_held` and not in `lists_held_within`."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    checks = _checks(10, 10, set(range(8)))
    for c in checks:
        if int(c["series"][3:]) >= 4:  # series 4 to 7 held by a wide band, 8 and 9 not held
            c.update(band_lo=80, band_n=19)
            c["by_kind"]["ids"]["width"] = 19
    out = AN.validation_summary(checks)
    within = out["lists_held_within"]
    assert (out["lists_held"]["k"], within["k"], within["n"], within["series"]) == (80, 40, 100, 10)
    w = AN.wilson(40, 100)
    assert within["lo"] < w["lo"] - 0.05 and within["hi"] > w["hi"] + 0.05
    assert out["grch38"]["lists_held_within"]["k"] == 40 and out["by_kind_ids"]["lists_held_within"]["k"] == 40
    assert out["by_reference"]["release:98"]["held_within"]["k"] == 40
    assert out["vendor_references"]["lists_held_within"]["n"] == 0
    assert out["other_references"]["lists_held_within"]["k"] == 40
    assert out["by_length_within"]["1k-10k"]["k"] == 40 and out["by_length"]["1k-10k"]["k"] == 80


def test_a_median_over_lists_has_its_interval_by_a_bootstrap_over_series():
    """Where a series gives several values to a median (its lists' band widths, its lists' sizes), the median and its
    counts are the values', its interval the bootstrap over series (a series' values resampled together, seeded), with
    the series counted beside it: wider than the resampling of values where the values cluster in their series. The
    share of whole lists dated within two releases has the bootstrap over series as well."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    checks = _checks(10, 10, set(range(10)))
    for c in checks:
        c["band_n"] = int(c["series"][3:]) + 1
    width = AN.validation_summary(checks)["width"]
    plain = AN.median_ci([c["band_n"] for c in checks])
    assert {k: width[k] for k in ("n", "median", "mean", "p10", "p90")} == \
        {k: plain[k] for k in ("n", "median", "mean", "p10", "p90")} and width["series"] == 10
    assert width["hi"] - width["lo"] > plain["hi"] - plain["lo"] + 1
    assert AN.validation_summary(checks)["width"] == width  # seeded
    ov = [dict(list=f"L{u}_{i}", series=f"GSE{u}", organism="mus_musculus", content=f"c{u}_{i}",
               ids_band=list(range(97, 99 if u < 5 else 102)), ids_coding_share=0.95, ids_n=1000 * (u + 1))
          for u in range(10) for i in range(10)]
    whole = AN.part_partial(ov, {})["whole"]
    w2 = whole["within_two"]
    assert (w2["k"], w2["n"], w2["series"]) == (50, 100, 10)
    assert w2["lo"] < AN.wilson(50, 100)["lo"] - 0.05
    assert whole["size"]["series"] == 10 and whole["width"]["series"] == 10 and whole["width"]["median"] == 3.5


def test_the_median_of_a_resample_is_the_middle_of_the_values_its_series_draw():
    """`unit_bootstrap.median_interval` gives the ends of the medians that `statistics.median` gives on each
    resample's values, every resample drawn by `resamples` from the same seed."""
    import statistics

    import numpy as np

    from idtrack_reproducibility.experiments import unit_bootstrap as UB
    rng = np.random.default_rng(1)
    units = rng.integers(0, 7, size=40)
    units[:7] = np.arange(7)
    values = rng.integers(0, 30, size=40).tolist()
    meds = []
    for idx in UB.resamples(7, 5, b=300):
        for row in idx:
            meds.append(statistics.median([v for i in row for v, u in zip(values, units) if u == i]))
    assert UB.median_interval(values, units.tolist(), 5, b=300) == UB.ends(meds)


def test_the_routes_compared_carry_their_answer_sets_size_and_narrow_hits():
    """Each route on the common stated lists, one rule for every route: its shares by the bootstrap over series, the
    median size of its answer set over the lists it answered (a tie's size, a band's span), and the share of the
    lists whose answer set holds the stated release and is at most `WITHIN` releases (a list not answered: not
    held)."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    rows_ = []
    for u in range(10):
        for i in range(10):
            gv = (98, {98}) if u < 5 else (90, {89, 90})
            rows_.append(dict(list=f"L{u}_{i}", series=f"GSE{u}", organism="mus_musculus", fold="open",
                              band=[80, 100], stated=[98], answers=dict(genevintage=gv, overlap=(None, (80, 100)))))
    out = AN.guessers_common(rows_)["by_organism"]["mus_musculus"]
    every = out["every_stated"]
    g, o, c = every["genevintage"], every["overlap"], every["cbgenes_ids"]
    assert (g["stated_in_answer_set"]["k"], g["stated_in_answer_set"]["series"]) == (50, 10)
    assert g["stated_in_answer_set"]["lo"] < AN.wilson(50, 100)["lo"] - 0.05
    gm = g["answer_set_median"]
    assert (gm["median"], gm["n"], gm["series"]) == (1.5, 100, 10)
    assert g["stated_in_set_within"]["k"] == 50 and g["stated_exact"]["k"] == 50
    assert (o["stated_in_answer_set"]["k"], o["stated_in_set_within"]["k"]) == (100, 0)
    assert o["answer_set_median"]["median"] == 21
    assert o["stated_exact"] is None
    assert c["answer_set_median"] == dict(n=0, series=0) and c["stated_in_set_within"]["k"] == 0
    assert out["common"]["genevintage|overlap"]["genevintage"]["answer_set_median"]["median"] == 1.5


def test_the_case_the_paper_opens_on_is_declared_once_by_the_survey_and_both_instances_are_published():
    """The series the paper opens on and its two samples are written in one module of the survey, which the paper's
    cases read (no experiment's code imports the paper's); the instance's files are published."""
    import fnmatch
    import pathlib
    from idtrack_reproducibility.experiments.survey import case as CASE
    from idtrack_reproducibility.experiments.survey import steps as SS
    from idtrack_reproducibility.paper import cases as PC
    assert PC.FIG1["series"] == CASE.SERIES and len(CASE.SAMPLES) == 2
    assert "records/census/instance.json" in SS.PUBLISH
    for series in (CASE.SERIES, "GSE1"):
        assert any(fnmatch.fnmatch(f"records/census/instance_{series}.json", p) for p in SS.PUBLISH)
    assert not any(fnmatch.fnmatch("records/census/instance_compare.json", p) for p in SS.PUBLISH)
    src = pathlib.Path(CASE.__file__).parents[2]
    holders = sorted(p for p in src.rglob("*.py")
                     if any(a in p.read_text(encoding="utf-8") for a in (CASE.SERIES, *CASE.SAMPLES)))
    assert holders == [pathlib.Path(CASE.__file__)]
    importers = [p for p in (src / "experiments").rglob("*.py")
                 if "idtrack_reproducibility.paper" in p.read_text(encoding="utf-8")
                 or "from idtrack_reproducibility import paper" in p.read_text(encoding="utf-8")]
    assert importers == []


def test_the_instance_step_opens_the_rules_instance_and_the_case_and_prints_no_content(monkeypatch, tmp_path, capsys):
    from idtrack_reproducibility.experiments.survey import case as CASE
    from idtrack_reproducibility.experiments.survey import census as CE
    from idtrack_reproducibility.experiments.survey import instance as IN
    monkeypatch.setattr(CE, "rec", lambda n: str(tmp_path / n))
    (tmp_path / "instance.json").write_text(json.dumps(dict(series="GSE1", organism="mus_musculus",
                                                            samples=[dict(sample="GSM1"), dict(sample="GSM2")])))
    fetched, opened = [], []
    monkeypatch.setattr(IN, "fetch", lambda series=None, samples=None: fetched.append((series, list(samples))))
    monkeypatch.setattr(IN, "sample_files", lambda acc, s: [dict(name=f"{s}_genes.tsv.gz", kind="list"),
                                                            dict(name=f"{s}_matrix.mtx.gz", kind="mtx"),
                                                            dict(name=f"{s}_barcodes.tsv.gz", kind="barcodes")])

    def opening(series, samples, graph=None, organism="homo_sapiens"):
        opened.append((series, samples, graph, organism))
        (tmp_path / f"instance_{series}.json").write_text(json.dumps({"measures": "a value not to print"}))
        return {}
    monkeypatch.setattr(IN, "opening", opening)
    assert IN.main(["opening", "--graph", "g.npz"]) == 0
    assert fetched == [("GSE1", ["GSM1", "GSM2"]), (CASE.SERIES, list(CASE.SAMPLES))]
    assert [(o[0], o[3]) for o in opened] == [("GSE1", "mus_musculus"), (CASE.SERIES, CASE.ORGANISM)]
    assert opened[1][1] == [(s, f"{s}_genes.tsv.gz", f"{s}_matrix.mtx.gz") for s in CASE.SAMPLES]
    printed = capsys.readouterr().out
    assert "a value not to print" not in printed and f"instance_{CASE.SERIES}.json" in printed


def _gz(text):
    return gzip.compress(text.encode())


def test_the_instances_file_names_what_it_states_by_field(monkeypatch, tmp_path):
    """Each list by its role (the older by its ids' band by overlap, whatever the order given), its dated range as
    low and high; the top rows keyed by name with their rank and each sample's value by role; the whole lists' joins
    by join, outcome and half."""
    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.survey import census as CE
    from idtrack_reproducibility.experiments.survey import instance as IN
    monkeypatch.setattr(CE, "rec", lambda n: str(tmp_path / n))
    ids = [f"ENSG{i:011d}" for i in range(1, 6)]
    old = [(ids[0], "A"), (ids[1], "B"), (ids[2], "C"), (ids[3], "D")]
    new = [(ids[0], "A"), (ids[1], "B2"), (ids[2], "C"), (ids[4], "F")]
    counts = {"old": [500, 300, 100, 60], "new": [480, 320, 90, 70]}
    files = {}
    for tag, feats in (("old", old), ("new", new)):
        files[(tag, "list")] = _gz("".join(f"{i}\t{n}\tGene Expression\n" for i, n in feats))
        files[(tag, "mtx")] = _gz("%%MatrixMarket matrix coordinate integer general\n%\n4 1 4\n"
                                  + "".join(f"{k} 1 {v}\n" for k, v in enumerate(counts[tag], 1)))
    monkeypatch.setattr(IN, "stored", lambda sample, name: files[(sample, name)])
    bands = {"old": [80, 81], "new": [100, 101, 102]}
    monkeypatch.setattr(IN, "overlap_of", lambda side, organism: [
        dict(sample=x["sample"], ids=dict(band=bands[x["sample"]]), names=dict(band=bands[x["sample"]]))
        for x in side])
    out = IN.opening("GSE9", [("new", "list", "mtx"), ("old", "list", "mtx")], top=10)
    assert json.loads((tmp_path / "instance_GSE9.json").read_text()) == json.loads(json.dumps(out, default=sorted))
    lists = out["lists"]
    assert (lists["older"]["sample"], lists["older"]["low"], lists["older"]["high"]) == ("old", 80, 81)
    assert (lists["newer"]["sample"], lists["newer"]["low"], lists["newer"]["high"]) == ("new", 100, 102)
    assert (lists["older"]["rows"], lists["older"]["molecules"]) == (4, 960)
    top = out["measures"]["log2_ratio"]["top"]
    assert isinstance(top, dict) and top["B"]["molecules"] == {"older": 300, "newer": 0}
    assert top["B2"]["molecules"] == {"older": 0, "newer": 320} and top["B"]["one_gene_two_names"]
    assert sorted(r["rank"] for r in top.values()) == list(range(1, len(top) + 1))
    whole = out["whole_lists"]["older_to_newer"]
    assert whole["by_name"]["meet_same_gene"]["all"] == 2 and whole["by_id"]["meet"]["all"] == 3
    half = FO.fold(ids[1])
    assert whole["by_name"]["no_partner"][half] >= 1
    for cells in whole.values():
        for cell in cells.values():
            assert cell["all"] == sum(v for k, v in cell.items() if k != "all")
