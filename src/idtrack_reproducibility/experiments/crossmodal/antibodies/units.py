"""The units of the task `antibodies` and their truth.

Usage:
    python -m idtrack_reproducibility.experiments.crossmodal.antibodies.units

A unit is an antibody of the study's 3' panel (the table's first sheet, `#protein`, with the matrix's feature name),
isotype controls left out. Its identifier is the name a user looks up: the feature name, with a trailing `-<n>` removed
where it marks a second clone of one target (every feature of that base name states one specificity, and the base
occurs at least twice). Fold unit: that name; cluster: the panel (one: intervals are over antibodies). Target: the
genes of the target release (primary assembly).

**The truth** is the authors' own gene per antibody (their Ensembl gene id, at the target), checked against the two
curated lists of CD designations: the committee's `cd` column (HGNC) and UniProt's `cdlist.txt` (each entry's Ensembl
genes by UniProt's own mapping), a name written without its last letter or digit (`CD16`) taking the designations it
heads (`CD16a`, `CD16b`). An antibody is `decided` when the authors name one gene of the target and the curated lists
name no gene or name that gene among theirs; `undecided` (truth_by `records_disagree`) when the curated lists name
other genes only; `undecided` (truth_by `no_single_gene`) when the authors name no gene or several (a complex, a T-cell
receptor segment or chain pair): the names that no gene-identifier route can read, counted apart. `near` holds the
curated genes and the authors' genes together.
"""
import collections
import gzip
import re
import zipfile
import xml.etree.ElementTree as ET

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.target import TARGET

TASK = "antibodies"
TABLE = "hao2021_3p"
ORG = "homo_sapiens"
CONTROL = re.compile(r"^(Rat|Rag|Mouse|Armenian|Hamster)?-?Ig[GMAE]?\d?[a-c]?(-\d)?$|^Ig[GA]\d", re.I)
NS = {"m": "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
      "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
      "p": "http://schemas.openxmlformats.org/package/2006/relationships"}


def first_sheet(path):
    """The first sheet of an .xlsx workbook as a table (its first row the header), read from its XML parts."""
    z = zipfile.ZipFile(path)
    shared = [("".join(t.text or "" for t in si.iter(f"{{{NS['m']}}}t")))
              for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si", NS)]
    wb = ET.fromstring(z.read("xl/workbook.xml"))
    rid = wb.find("m:sheets/m:sheet", NS).get(f"{{{NS['r']}}}id")
    rels = {r.get("Id"): r.get("Target") for r in ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
    target = rels[rid].lstrip("/")
    sheet = ET.fromstring(z.read(target if target.startswith("xl/") else "xl/" + target))
    rows = []
    for row in sheet.iter(f"{{{NS['m']}}}row"):
        vals = {}
        for c in row.findall("m:c", NS):
            col = re.match(r"[A-Z]+", c.get("r")).group(0)
            v = c.find("m:v", NS)
            if v is None:
                t = c.find("m:is/m:t", NS)
                vals[col] = t.text if t is not None else ""
            else:
                vals[col] = shared[int(v.text)] if c.get("t") == "s" else v.text
        rows.append(vals)
    cols = sorted({k for r in rows for k in r}, key=lambda k: (len(k), k))
    head = [rows[0].get(k, "") for k in cols]
    return pd.DataFrame([[r.get(k, "") for k in cols] for r in rows[1:]], columns=head)


def lookup_names(features, spec):
    """The name a user looks up for each feature (the module's rule for a second clone)."""
    groups = collections.defaultdict(set)
    for f in features:
        if re.search(r"-\d$", f):
            groups[re.sub(r"-\d$", "", f)].add(spec[f].strip())
    count = collections.Counter(re.sub(r"-\d$", "", f) for f in features)

    def query(name):
        b = re.sub(r"-\d$", "", name)
        return b if b != name and len(groups[b]) == 1 and count[b] >= 2 else name
    return {f: query(f) for f in features}


def heads(name, keys):
    """The curated designations a name stands for: itself, else those it heads (`CD16` -> `CD16A`, `CD16B`)."""
    u = name.upper()
    if u in keys:
        return [u]
    tail = r"\d" if u and u[-1].isalpha() else r"[A-Z]"
    return [k for k in keys if re.fullmatch(re.escape(u) + tail, k)]


def curated(organism=ORG):
    """{CD designation: Ensembl genes} of the committee's `cd` column and of UniProt's CD list (by UniProt's mapping)."""
    h = C.read_tsv(C.truth(organism, "hgnc", "hgnc_complete_set.txt"))
    h = h[h["status"] == "Approved"]
    hg = collections.defaultdict(set)
    for cd, e in zip(h["cd"], h["ensembl_gene_id"]):
        for c in cd.split("|"):
            if c and e:
                hg[c.upper()].add(e)
    accs = collections.defaultdict(set)
    rx = re.compile(r"^(CDw?\d+[a-z]?\d?)\s+(\S+_HUMAN)\s+([OPQ]\d\w{3}\d|[A-NR-Z]\d[A-Z][A-Z0-9]{2}\d(?:[A-Z][A-Z0-9]{2}\d)?)\s")
    for line in open(C.raw(TASK, "uniprot/cdlist.txt"), encoding="utf-8", errors="replace"):
        m = rx.match(line)
        if m:
            accs[m.group(1).upper()].add(m.group(3))
    need = set().union(*accs.values()) if accs else set()
    mp = {a: v for a, v in C.uniprot_mapping(organism).items() if a in need}
    up = {k: {e for a in v for e in mp.get(a, ((), ()))[1]} for k, v in accs.items()}
    return hg, up


def build():
    raw = C.raw(TASK, "hao2021")
    sheet = first_sheet(f"{raw}/GSE164378_Antibody_HTO_info.xlsx")
    sheet["#protein"] = sheet["#protein"].astype(str).str.replace("_", "-")  # the matrix's feature names
    feats = [ln.split("\t")[0] for ln in gzip.open(f"{raw}/GSM5008738_ADT_3P-features.tsv.gz", "rt").read().splitlines()]
    if sorted(feats) != sorted(sheet["#protein"]):
        raise ValueError("the panel's feature names differ from its table")
    spec = dict(zip(sheet["#protein"], sheet["Specificity"].astype(str)))
    q = lookup_names(feats, spec)
    g_target = set(C.ensembl_genes(ORG, TARGET)["gene_id"])
    hg, up = curated()
    rows = []
    for i, r in sheet.reset_index(drop=True).iterrows():
        name = r["#protein"]
        if CONTROL.match(name):
            continue
        query = q[name]
        authors = [e for e in re.split(r"[;,/ ]+", str(r["Ensembl Gene Id"])) if e.startswith("ENSG")]
        cur = set()
        for k in heads(query, set(hg)):
            cur |= hg[k]
        for k in heads(query, set(up)):
            cur |= up[k]
        a_target = [e for e in authors if e in g_target]
        if len(authors) != 1:
            status, truth, by = "undecided", "", "no_single_gene"
        elif not a_target:
            status, truth, by = "undecided", "", "authors_gene_not_at_target"
        elif cur and a_target[0] not in cur:
            status, truth, by = "undecided", "", "records_disagree"
        else:
            status, truth, by = "decided", a_target[0], "record" if not cur else "record_and_curated"
        rows.append(dict(task=TASK, table=TABLE, row=str(i), unit=query, fold=C.fold_of(query), cluster=TABLE,
                         organism=ORG, target_release=str(TARGET), id=query, id_db="name", id_kind=C.kind(query),
                         id_status="", name=str(r["Specificity"]), truth=truth, truth_status=status, truth_by=by,
                         near=C.join(set(authors) | cur), feature=name, authors=C.join(authors),
                         curated=C.join(cur)))
    return pd.DataFrame(rows)


def main(argv=None):
    u = build()
    C.write_tsv(u, C.tables(TASK, "units.tsv.gz"), C.UNIT_COLUMNS)
    print(u.groupby(["truth_status", "truth_by"]).size())


if __name__ == "__main__":
    main()
