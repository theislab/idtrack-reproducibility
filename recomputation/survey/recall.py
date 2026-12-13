"""How many census series that the patterns classed `neither` (no release, no reference named) do mention a release in
words the patterns miss? A seeded sample of this script's own (seed 4242) of `neither` series; their SOFT heads read
from the survey's store (read only); every line of any field (not only the FIELDS the patterns read) searched with
loose expressions; the hits written for reading.

Usage: python recall.py
Reads (data root): experiments/survey/records/census/stated.jsonl and the sampled series' SOFT heads
(experiments/survey/raw/<accession>/<accession>_family.soft.gz.range-0-4194303).
Writes out/recall_hits.tsv in the output folder (one row per hit) and prints counts.
"""
import collections
import json
import os
import random
import re
import sys
import zlib

from common import DATA, out_folder

R = str(DATA) + "/experiments/survey"
OUT = str(out_folder("survey") / "out")
os.makedirs(OUT, exist_ok=True)
REL = {"states_release": {"ensembl_release", "ensembl_gtf", "ensembl_ftp_release", "assembly_dot_release",
                          "gencode_release", "gencode_file"},
       "names_reference": {"tenx_refdata", "tenx_genome_package", "tenx_genome_vpackage", "tenx_package"}}
FIELDS = ("!Sample_data_processing", "!Sample_description", "!Series_overall_design", "!Series_summary",
          "!Sample_extract_protocol_ch1", "!Series_data_processing")
LOOSE = {
    "ensembl_num": re.compile(r"ensembl[^\n]{0,40}?\b(\d{2,3})\b", re.I),
    "gencode_num": re.compile(r"gencode[^\n]{0,30}?\b(M?\d{1,2})\b", re.I),
    "release_num": re.compile(r"\brelease[\s_-]*(\d{2,3})\b", re.I),
    "refdata": re.compile(r"refdata|\b(GRCh38|mm10|hg19|GRCm39)[-_ ]?(v?\d\.\d\.\d|20\d\d-A)", re.I),
    "dot_release": re.compile(r"(GRCh3[78]|GRCm3[89])[._-]?(r|release|v)?\.?(\d{2,3})\b", re.I),
}


def lines(path):
    data = open(path, "rb").read()
    d = zlib.decompressobj(16 + zlib.MAX_WBITS)
    try:
        txt = d.decompress(data)
    except zlib.error:
        txt = b""
    return txt.decode("utf-8", "replace").splitlines()


def classify(st):
    pats = {e["pattern"] for rel in (st.get("releases") or {}).values() for ev in rel.values() for e in ev}
    if pats & REL["states_release"]:
        return "states_release"
    if pats & REL["names_reference"]:
        return "names_reference"
    return "neither"


def main():
    st = {}
    with open(R + "/records/census/stated.jsonl") as fh:
        for line in fh:
            try:
                r = json.loads(line)
            except json.JSONDecodeError:
                continue
            st[r["accession"]] = r
    pool = sorted(a for a, s in st.items() if s.get("stated") is not None and classify(s) == "neither")
    rng = random.Random(4242)
    pick = rng.sample(pool, 400)
    out = open(OUT + "/recall_hits.tsv", "w")
    out.write("accession\twhere\tkind\ttext\n")
    c = collections.Counter()
    any_in_fields = 0
    any_anywhere = 0
    read = 0
    for a in pick:
        p = f"{R}/raw/{a}/{a}_family.soft.gz.range-0-4194303"
        if not os.path.exists(p):
            c["no_soft"] += 1
            continue
        read += 1
        hit_f = hit_a = False
        for ln in lines(p):
            field = ln.split(" = ", 1)[0]
            for k, rx in LOOSE.items():
                m = rx.search(ln)
                if m:
                    inf = field in FIELDS
                    hit_a = True
                    hit_f = hit_f or inf
                    c[(k, inf)] += 1
                    out.write(f"{a}\t{'field' if inf else field}\t{k}\t{ln[max(0, m.start() - 60): m.end() + 60]}\n")
        any_in_fields += hit_f
        any_anywhere += hit_a
    out.close()
    print(dict(pool=len(pool), sampled=len(pick), read=read, series_with_a_loose_hit_in_fields=any_in_fields,
               series_with_a_loose_hit_anywhere=any_anywhere, counts={str(k): v for k, v in c.items()}))


if __name__ == "__main__":
    sys.exit(main())
