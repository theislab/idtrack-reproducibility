"""The inputs of the task `arrays`, once, into `raw/arrays/` (store.py), and the rule that chooses the platforms.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.arrays.fetch

**The rule** (docs/experiments/crossmodal.md, `arrays`): per organism, GEO's platform records (E-utilities `esearch`
and `esummary` on the database `gds`, entry type `gpl`) ranked by the number of samples GEO lists; array
technologies only (`ARRAY_TECHNOLOGIES`); a platform whose title says it measures no gene expression (`NOT_EXPRESSION`:
methylation, microRNA, genotyping, copy number, ChIP) is skipped; the first `PER_ORGANISM` whose probe sequences are
public: a Bioconductor probe package named for the chip (the bracketed chip name of the title, lower-cased, with
everything but letters and digits removed, then `probe` or `v1probe`, in Bioconductor's PACKAGES of the store), else a
column `SEQUENCE` of DNA in GEO's own platform table.

**Files.** The platform lists and the PACKAGES file; per chosen platform GEO's annotation file (`<GPL>.annot.gz`:
the gene symbol and NCBI gene id of every probe set, of the file's date) and the probe sequences (the probe package's
source tarball, or GEO's platform table); Ensembl 115's cDNA and ncRNA FASTA files of each organism with their
CHECKSUMS (checked). Files fetched before by the trials of this task are taken in with their address, time and sha256
(`IMPORTED`; the trials' folder is `$IDTRACK_CROSSMODAL_TRIALS`, else the address is fetched).
"""
import glob
import json
import os
import re
import subprocess

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store as S

TASK = "arrays"
ORGANISMS = {"homo_sapiens": "Homo sapiens", "mus_musculus": "Mus musculus"}
PER_ORGANISM = 2
ARRAY_TECHNOLOGIES = ("in situ oligonucleotide", "oligonucleotide beads", "spotted oligonucleotide",
                      "spotted DNA/cDNA")
NOT_EXPRESSION = re.compile(r"methyl|mirna|microrna|\bmir\b|snp|genotyp|cgh|copy number|chip-chip|\bchip\b",
                            re.IGNORECASE)
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
BIOC = "https://bioconductor.org/packages/release/data/annotation/src/contrib"
ENSEMBL = "https://ftp.ensembl.org/pub/release-115/fasta"
FASTA = {"homo_sapiens": ("Homo_sapiens.GRCh38.cdna.all.fa.gz", "Homo_sapiens.GRCh38.ncrna.fa.gz"),
         "mus_musculus": ("Mus_musculus.GRCm39.cdna.all.fa.gz", "Mus_musculus.GRCm39.ncrna.fa.gz")}
# (task, path in the store, address, sha256, file in the trials' folder): fetched by the trials, taken in as they are
IMPORTED = [
    ("arrays", "ensembl/homo_sapiens/Homo_sapiens.GRCh38.cdna.all.fa.gz",
     f"{ENSEMBL}/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz",
     "93af088ed22a46daa9645fc6292fb120c1e4ffe791d24abbcbd35062666c03f1",
     "functional_cancer/fetched/ensembl115_Homo_sapiens.GRCh38.cdna.all.fa.gz"),
    ("arrays", "ensembl/homo_sapiens/cdna_CHECKSUMS", f"{ENSEMBL}/homo_sapiens/cdna/CHECKSUMS",
     "6565ae8d50a81641f2442e3867b63fde830a17671a1db84cfbcb7aca011f7aea",
     "functional_cancer/fetched/ensembl115_cdna_CHECKSUMS"),
    ("arrays", "ensembl/homo_sapiens/Homo_sapiens.GRCh38.ncrna.fa.gz",
     f"{ENSEMBL}/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz",
     "7825db09257902df82172928537c1da16cfe79edcca56425556f74f1507437a0",
     "functional_cancer/fetched/ensembl115_Homo_sapiens.GRCh38.ncrna.fa.gz"),
    ("arrays", "ensembl/homo_sapiens/ncrna_CHECKSUMS", f"{ENSEMBL}/homo_sapiens/ncrna/CHECKSUMS",
     "d907832c1bd12ecdeb3ba738103f3c1e2b4defc3d6c22fef8939535d6d86316c",
     "functional_cancer/fetched/ensembl115_ncrna_CHECKSUMS"),
    ("arrays", "bioconductor/hgu133plus2probe_2.18.0.tar.gz", f"{BIOC}/hgu133plus2probe_2.18.0.tar.gz",
     "ac69f81034177b08b14d192ed1bc214968bc7f318c5047db06b1a71d4d37aff5",
     "functional_cancer/fetched/hgu133plus2probe_2.18.0.tar.gz"),
    ("arrays", "geo/GPL570/GPL570.annot.gz",
     "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz",
     "d7cd44352127b1e34f3a720ebea86093ef255a38f1612a85a2962b71bde8f394", "connected:geo/GPL570/GPL570.annot.gz"),
]


def _trial_file(src):
    """A file fetched before: in the trials' folder, or (`connected:<path>`) in the connected experiment's store."""
    if src.startswith("connected:"):
        return C.other_store("connected", "raw", src.split(":", 1)[1])
    base = os.environ.get("IDTRACK_CROSSMODAL_TRIALS", "")
    return os.path.join(base, src) if base else ""


def _trial_time(src, digest):
    """The time the trial recorded for the file (its SOURCES.tsv row), or empty."""
    if src.startswith("connected:"):
        idx = C.other_store("connected", "raw", "SOURCES.tsv")
        col_sha, col_time = "sha256", "time"
    else:
        idx = os.path.join(os.environ.get("IDTRACK_CROSSMODAL_TRIALS", ""), src.split("/")[0], "fetched",
                           "SOURCES.tsv")
        col_sha, col_time = "sha256", "time"
    if not os.path.exists(idx):
        return ""
    for r in C.read_tsv(idx).to_dict("records"):
        if r.get(col_sha) == digest:
            return r.get(col_time, "")
    return ""


def take_in(task, imported):
    index = S.read_index(task)
    for t, path, address, digest, src in imported:
        if t != task or path in index:
            continue
        f = _trial_file(src)
        if f and os.path.exists(f):
            S.import_local(task, path, f, address, _trial_time(src, digest), digest)
        else:
            S.fetch(task, address, path)


def platform_records(organism):
    """GEO's platform records of an organism: (samples, accession, technology, title), most samples first."""
    org = ORGANISMS[organism].replace(" ", "_")
    rows = []
    for p in sorted(glob.glob(C.raw(TASK, "geo", f"esummary_gpl_{org}_*.json"))):
        d = json.load(open(p))["result"]
        for k in d["uids"]:
            x = d[k]
            rows.append((int(x.get("n_samples") or 0), x["accession"], x.get("ptechtype", ""), x["title"]))
    return sorted(rows, key=lambda r: (-r[0], r[1]))


def bioconductor_packages():
    p = S.stored(TASK, "bioconductor/PACKAGES")
    txt = open(p).read() if p else ""
    return dict(re.findall(r"^Package: (\S+)\nVersion: (\S+)", txt, re.M))


def chip_name(title):
    m = re.match(r"\s*\[([^\]]+)\]", title)
    return re.sub(r"[^a-z0-9]", "", m.group(1).lower()) if m else ""


def gpl_folder(gpl):
    digits = gpl[3:]
    return f"GPL{digits[:-3]}nnn" if len(digits) > 3 else "GPLnnn"


def table_has_sequence(path):
    """Whether GEO's platform table (SOFT text) has a column SEQUENCE holding DNA."""
    head, col = None, None
    with C.open_text(path) as fh:
        for line in fh:
            if line.startswith("!platform_table_begin"):
                head = fh.readline().rstrip("\n").split("\t")
                if "SEQUENCE" not in head:
                    return False
                col = head.index("SEQUENCE")
                row = fh.readline().rstrip("\n").split("\t")
                return len(row) > col and re.fullmatch(r"[ACGTacgt]{20,}", row[col] or "") is not None
    return False


def geo_table_path(gpl):
    return f"geo/{gpl}/{gpl}_table.txt"


def geo_table_address(gpl):
    return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gpl}&targ=self&form=text&view=full"


def choose(organism, fetch=False):
    """The platforms of an organism by the rule: dicts of gpl, title, samples, technology, sequences (`bioconductor`
    or `geo_table`), package and version, and the platforms skipped before them with why."""
    pk = bioconductor_packages()
    chosen, skipped = [], []
    for samples, gpl, tech, title in platform_records(organism):
        if len(chosen) == PER_ORGANISM:
            break
        if tech not in ARRAY_TECHNOLOGIES:
            continue
        if NOT_EXPRESSION.search(title):
            skipped.append(dict(gpl=gpl, title=title, samples=samples, why="measures no gene expression"))
            continue
        name = chip_name(title)
        pkg = next((n for n in (f"{name}probe", f"{name}v1probe") if name and n in pk), None)
        d = dict(organism=organism, gpl=gpl, title=title, samples=samples, technology=tech)
        if pkg:
            chosen.append(dict(d, sequences="bioconductor", package=pkg, version=pk[pkg]))
            continue
        path = geo_table_path(gpl)
        local = S.stored(TASK, path) or (S.fetch(TASK, geo_table_address(gpl), path) if fetch else None)
        if local and table_has_sequence(local):
            chosen.append(dict(d, sequences="geo_table", package="", version=""))
        else:
            skipped.append(dict(gpl=gpl, title=title, samples=samples, why="no public probe sequences"
                                if local else "platform table not stored"))
    return chosen, skipped


def check_checksums(fasta, checksums):
    """Ensembl's CHECKSUMS (the BSD sum and blocks of `sum`) of a file, checked; raises on a difference."""
    want = None
    for line in open(checksums):
        f = line.split()
        if len(f) >= 3 and f[2] == os.path.basename(fasta):
            want = (int(f[0]), int(f[1]))
    if want is None:
        return
    f = subprocess.run(["sum", fasta], capture_output=True, text=True, check=True).stdout.split()
    got = (int(f[0]), int(f[1]))
    if got != want:
        raise ValueError(f"{fasta}: CHECKSUMS {want}, file {got}")


def fetch_transcripts(organism):
    for fn in FASTA[organism]:
        kind = "cdna" if ".cdna." in fn else "ncrna"
        S.fetch(TASK, f"{ENSEMBL}/{organism}/{kind}/{fn}", f"ensembl/{organism}/{fn}")
        S.fetch(TASK, f"{ENSEMBL}/{organism}/{kind}/CHECKSUMS", f"ensembl/{organism}/{kind}_CHECKSUMS")


def transcripts_files(organism):
    return [C.raw(TASK, "ensembl", organism, fn) for fn in FASTA[organism]]


def main():
    take_in(TASK, IMPORTED)
    S.fetch(TASK, f"{BIOC}/PACKAGES", "bioconductor/PACKAGES")
    for organism, name in ORGANISMS.items():
        tag = name.replace(" ", "_")
        p = S.fetch(TASK, f"{EUTILS}/esearch.fcgi", f"geo/esearch_gpl_{tag}.json",
                    params=dict(db="gds", term=f'"{name}"[Organism] AND gpl[Entry Type]', retmax=20000,
                                retmode="json"))
        ids = json.load(open(p))["esearchresult"]["idlist"]
        for i in range(0, len(ids), 400):
            S.fetch(TASK, f"{EUTILS}/esummary.fcgi", f"geo/esummary_gpl_{tag}_{i:05d}.json", method="POST",
                    data=dict(db="gds", id=",".join(ids[i:i + 400]), retmode="json"))
        fetch_transcripts(organism)
        for fn in FASTA[organism]:
            kind = "cdna" if ".cdna." in fn else "ncrna"
            check_checksums(C.raw(TASK, "ensembl", organism, fn), C.raw(TASK, "ensembl", organism,
                                                                        f"{kind}_CHECKSUMS"))
        chosen, skipped = choose(organism, fetch=True)
        for c in chosen:
            gpl = c["gpl"]
            S.fetch(TASK, f"https://ftp.ncbi.nlm.nih.gov/geo/platforms/{gpl_folder(gpl)}/{gpl}/annot/{gpl}.annot.gz",
                    f"geo/{gpl}/{gpl}.annot.gz")
            if c["sequences"] == "bioconductor":
                fn = f"{c['package']}_{c['version']}.tar.gz"
                S.fetch(TASK, f"{BIOC}/{fn}", f"bioconductor/{fn}")
            print(organism, gpl, c["samples"], c["sequences"], c["package"], c["title"])
        for s in skipped:
            print(organism, "skipped", s["gpl"], s["samples"], s["why"], s["title"])


if __name__ == "__main__":
    main()
