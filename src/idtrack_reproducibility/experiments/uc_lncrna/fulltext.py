"""What the papers' full texts print: every clone-based or accession-based name, the Ensembl gene ids printed beside a
name, the qPCR primers printed for a gene, the statements of the annotation used, and the coefficients of a risk
score. Independent of IDTrack.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.fulltext [--half open]

Reads the stored full texts (`raw/ncbi/pmc/*.xml`, `raw/epmc/fulltext/*.xml`; JATS) of the papers of
`tables/papers.tsv` of the half asked and writes, under `tables/` (the names below for the open half;
`<name>_sealed.tsv` for the sealed half, `<name>_both.tsv` for both; the steps read the open half and the sealed
half apart):

- `text_names.tsv`: `unit`, `name`, `kind`, `n` (mentions in the text, tables included);
- `printed_ids.tsv`: `unit`, `name`, `gene_id` (versionless), `where` (`row`: the same table row; `text`: the id
  within `ID_WINDOW` characters after the name, with no other name between): a second identifier the authors wrote;
- `primers.tsv`: `unit`, `label` (the gene the authors name for the primer pair, as written), `label_kind` (`clone`,
  `accession` or `other`), `forward`, `reverse` (5' to 3', upper case, `U` read as `T`), `where` (`row` or `text`);
- `statements.tsv`: `unit`, `kind` (`gencode`, `ensembl`, `assembly`, `source`), `value`, `context` (the sentence):
  the first reading of the annotation each paper used (`STATEMENTS`);
- `coefficients.tsv`: `unit`, `label`, `label_kind`, `coefficient`, `where` (`row`: a table whose header names a
  coefficient; `text`: a formula of products): the published risk score.

**Rules** (fixed before reading any answer):

- A *sequence* is a run of 15 to 40 bases (`A`, `C`, `G`, `T`, `U`; spaces allowed inside, as some tables break
  them), optionally written between `5'-` and `-3'`. A primer pair is the first two sequences after a gene label and
  before the next label; in a table, the label is the row's first cell that is not a sequence, or the label carried
  down from the row above when a row has no label (a pair split over two rows). The first sequence is the forward
  primer unless the text marks it reverse.
- A label is a gene name as written; its kind is `clone` or `accession` by `papers.CLONE` and `papers.ACCESSION`,
  otherwise `other` (protein-coding genes, reference genes, other lncRNA symbols).
- A coefficient is a signed decimal number; in a table, the column whose header holds `coef`, `β` or `beta` (and not
  `p`, `HR` or `CI`); in text, `<number> × <label>` or `<label> × <number>` inside a sentence that names a risk score.
"""
import argparse
import csv
import glob
import os
import re
import sys
import xml.etree.ElementTree as ET

from idtrack_reproducibility.experiments.uc_lncrna import papers as PA
from idtrack_reproducibility.experiments.uc_lncrna import paths as P

ID_WINDOW = 60
SEQ = re.compile(r"(?:5\s*['′’]\s*[-–]?\s*)?((?:[ACGTU]\s?){15,40})(?:\s*[-–]?\s*3\s*['′’])?")
SEQ_ONLY = re.compile(r"^[\s\W]*(?:(?:forward|reverse|sense|antisense|fw|fwd|rev|f|r)\b[\s:.-]*)?(?:5\s*['′’]\s*[-–]?\s*)?"
                      r"(?:[ACGTU]\s?){15,40}(?:\s*[-–]?\s*3\s*['′’])?[\s\W]*$", re.I)
ENSG = re.compile(r"\b(ENSG\d{11})(?:\.\d+)?\b")
REV = re.compile(r"\b(reverse|antisense|rev|R)\b\s*[:：]?\s*$", re.I)
FWD = re.compile(r"\b(forward|sense|fwd|fw|F)\b\s*[:：]?\s*$", re.I)
LABEL_TOKEN = re.compile(r"[A-Za-z][A-Za-z0-9]*(?:[-.][A-Za-z0-9]+)*")
NUM = re.compile(r"^[−–-]?\s*\d+(?:\.\d+)?(?:[eE][−-]?\d+)?$")
COEF_HEAD = re.compile(r"coef|β|beta", re.I)
NOT_COEF_HEAD = re.compile(r"\bp\b|p[- ]?value|\bHR\b|hazard|CI\b|95|exp", re.I)
PRODUCT = re.compile(r"([−–-]?\s*\d+\.\d+)\s*[×*xX∗]\s*(?:the\s+)?(?:expression\s+(?:level\s+)?(?:of\s+)?)?\(?"
                     r"([A-Za-z][\w.-]*\w)", re.I)
PRODUCT_R = re.compile(r"(?:expression\s+(?:level\s+)?(?:of\s+)?)?\(?([A-Za-z][\w.-]*\w)\)?\s*(?:expression)?\s*[×*xX∗]\s*"
                       r"\(?([−–-]?\s*\d+\.\d+)", re.I)
RISK = re.compile(r"risk\s*score|prognostic\s+(?:index|score)|risk\s+model", re.I)
# The first reading of the annotation a paper used: what its text says, with the sentence (fixed before reading).
STATEMENTS = [
    ("gencode", re.compile(r"GENCODE\s*(?:\(?\s*(?:v|version|release|rel\.?)\s*\.?\s*)?(\d{1,2})\b", re.I)),
    ("gencode", re.compile(r"\bGENCODE\s*v?(\d{1,2})\b", re.I)),
    ("ensembl", re.compile(r"Ensembl\s*(?:\(?\s*(?:release|version|v|build|rel\.?)\s*\.?\s*)(\d{2,3})\b", re.I)),
    ("ensembl", re.compile(r"\bGRCh3[78]\s*[.,(]?\s*(?:Ensembl\s*)?(?:release\s*)?(\d{2,3})\b")),
    ("assembly", re.compile(r"\b(GRCh37|GRCh38|hg19|hg38)\b", re.I)),
    ("source", re.compile(r"\b(TCGA|The Cancer Genome Atlas|GDC|Genomic Data Commons|UCSC Xena|TANRIC|GEPIA2?|"
                          r"HTSeq|FPKM|TPM|STAR|RSEM|cBioPortal|Firehose|GEO|Gene Expression Omnibus|microarray|"
                          r"Arraystar|Affymetrix|Agilent|NONCODE|LNCipedia|lncRNAdb|RefSeq|Vega|HAVANA)\b", re.I)),
]


def _articles_of(path):
    """[(PMCID, article element)] of a stored file: an NCBI batch (`pmc-articleset`) or one Europe PMC article."""
    root = ET.parse(path).getroot()
    arts = [root] if root.tag == "article" else root.findall("article")
    out = []
    for a in arts:
        pid = None
        for e in a.iter("article-id"):
            t = e.get("pub-id-type")
            if t in ("pmc", "pmcid", "pmcaid") and (e.text or "").strip():
                v = e.text.strip()
                pid = v if v.startswith("PMC") else "PMC" + v
                if t != "pmcaid":
                    break
        if pid:
            out.append((pid, a))
    return out


def stored_files():
    return sorted(glob.glob(P.raw("ncbi", "pmc", "*.xml"))) + sorted(glob.glob(P.raw("epmc", "fulltext", "*.xml")))


def stored_articles(whole=False):
    """{PMCID: stored file} of every article stored (with `whole`, only those with a body)."""
    out = {}
    for f in stored_files():
        try:
            arts = _articles_of(f)
        except ET.ParseError:
            continue
        for pid, a in arts:
            if whole and a.find("body") is None:
                continue
            if pid not in out or a.find("body") is not None:
                out[pid] = f
    return out


def text_of(e):
    return PA.DASH.sub("-", " ".join("".join(e.itertext()).split()))


def label_kind(label):
    if PA.CLONE.fullmatch(label):
        return "clone"
    if PA.ACCESSION.fullmatch(label):
        return "accession"
    return "other"


def clean_label(cell):
    """A gene label from a table cell or a span of text: the last gene-like token, without primer words."""
    t = PA.DASH.sub("-", cell)
    for rx in (PA.CLONE, PA.ACCESSION):
        m = rx.findall(t)
        if m:
            return m[-1]
    t = re.sub(r"\b(primers?|forward|reverse|sense|antisense|sequences?|for|of|the|and|human|gene|lncRNA|mRNA|qPCR|"
               r"qRT-PCR|RT-qPCR|PCR|F|R|Fw|Rv|Fwd|Rev)\b", " ", t, flags=re.I)
    toks = [x for x in LABEL_TOKEN.findall(t) if not re.fullmatch(r"[ACGTU]+", x) or len(x) < 8]
    return toks[-1] if toks else ""


def seqs(text):
    """[(sequence, reverse?)] in a text, in order; `reverse?` from the word just before the sequence."""
    out = []
    for m in SEQ.finditer(text):
        s = re.sub(r"\s", "", m.group(1)).upper().replace("U", "T")
        if not 15 <= len(s) <= 40 or len(set(s)) < 3:
            continue
        before = text[max(0, m.start() - 25):m.start()]
        out.append((s, bool(REV.search(before)), bool(FWD.search(before)), m.start(), m.end()))
    return out


def _pairs_from_stream(items):
    """Primer pairs from a stream of ('label', text) and ('seq', (seq, rev, fwd)) items."""
    out, label, got = [], None, []
    for kind, v in items:
        if kind == "label":
            label, got = v, []
            continue
        if label is None or len(got) >= 2:
            continue
        got.append(v)
        if len(got) == 2:
            (a, ra, fa), (b, rb, fb) = got
            if ra and not rb:
                a, b = b, a
            if a != b:
                out.append((label, a, b))
    return out


def table_rows(tw):
    """The rows of a table as lists of cell texts (header rows first), with the header's cells."""
    head, rows = [], []
    for tr in tw.iter("tr"):
        cells = [text_of(c) for c in tr if c.tag in ("td", "th")]
        if not cells:
            continue
        (head if tr.find("th") is not None and not rows else rows).append(cells)
    return head, rows


def primers_in_table(tw):
    _, rows = table_rows(tw)
    items, last = [], None
    for cells in rows:
        lab = None
        for c in cells:
            if c and not SEQ_ONLY.match(c) and not seqs(c):
                lab = clean_label(c)
                break
            if c and seqs(c) and not SEQ_ONLY.match(c):  # "RP11-xxx F: 5'-...-3'" in one cell
                lab = clean_label(c[: seqs(c)[0][3]])
                break
        if lab and lab != last:
            items.append(("label", lab))
            last = lab
        for c in cells:
            for s, r, f, _, _ in seqs(c):
                items.append(("seq", (s, r, f)))
    return _pairs_from_stream(items)


def primers_in_text(text):
    """Pairs in running text: a label (a name, or the token before the word 'primer'), then two sequences."""
    items, pos = [], 0
    found = seqs(text)
    for s, r, f, a, b in found:
        span = text[pos:a]
        lab = None
        names = list(PA.CLONE.finditer(span)) + list(PA.ACCESSION.finditer(span))
        if names:
            lab = max(names, key=lambda m: m.start()).group(1)
        else:
            m = list(re.finditer(r"([A-Za-z][\w.-]*\w)\s*(?:\(\w+\)\s*)?(?:-?specific\s+)?(?:primers?|forward|sense|F\b)",
                                 span, re.I))
            if m:
                lab = clean_label(m[-1].group(1))
        if lab:
            items.append(("label", lab))
        items.append(("seq", (s, r, f)))
        pos = b
    return _pairs_from_stream(items)


def coefficients_in_table(tw):
    head, rows = table_rows(tw)
    if not head:
        if not rows:
            return []
        head, rows = [rows[0]], rows[1:]
    hc = head[-1]
    cols = [i for i, h in enumerate(hc) if COEF_HEAD.search(h) and not NOT_COEF_HEAD.search(h)]
    if not cols:
        return []
    out = []
    for cells in rows:
        if len(cells) <= cols[0]:
            continue
        v = cells[cols[0]].replace("−", "-").replace("–", "-").replace(" ", "")
        if not NUM.match(v):
            continue
        lab = next((clean_label(c) for c in cells[: cols[0]] if c and not NUM.match(c.replace(" ", ""))), "")
        if lab:
            out.append((lab, float(v)))
    return out


def coefficients_in_text(text):
    out = []
    for sent in re.split(r"(?<=[.;])\s+(?=[A-Z])", text):
        if not RISK.search(sent):
            continue
        for rx, order in ((PRODUCT, "nl"), (PRODUCT_R, "ln")):
            for m in rx.finditer(sent):
                a, b = m.group(1), m.group(2)
                num, lab = (a, b) if order == "nl" else (b, a)
                num = num.replace("−", "-").replace("–", "-").replace(" ", "")
                lab = clean_label(lab)
                if lab and NUM.match(num) and not NUM.match(lab):
                    out.append((lab, float(num)))
    seen, uniq = set(), []
    for lab, v in out:
        if lab not in seen:
            seen.add(lab)
            uniq.append((lab, v))
    return uniq if len(uniq) >= 2 else []


def statements_in(a):
    """The statements of the methods sections (or of the whole body when no section is marked as methods)."""
    body = a.find("body")
    if body is None:
        return []
    secs = [s for s in body.iter("sec") if "method" in (s.get("sec-type") or "").lower()
            or re.search(r"method|material|data (?:collection|source|acquisition)|bioinformatic",
                         text_of(s.find("title")) if s.find("title") is not None else "", re.I)]
    text = " ".join(text_of(s) for s in secs) if secs else text_of(body)
    out = []
    for sent in re.split(r"(?<=[.;])\s+", text):
        for kind, rx in STATEMENTS:
            for m in rx.finditer(sent):
                out.append((kind, m.group(1), sent[:400]))
    seen, uniq = set(), []
    for k, v, c in out:
        key = (k, v.upper() if k != "source" else v.upper())
        if key not in seen:
            seen.add(key)
            uniq.append((k, v, c))
    return uniq


def printed_ids(a):
    """(name, gene id, where) of the Ensembl gene ids printed beside a clone or accession name."""
    out = set()
    for tw in a.iter("table-wrap"):
        _, rows = table_rows(tw)
        for cells in rows:
            row = " | ".join(cells)
            ids = set(ENSG.findall(row))
            nm = PA.names_in(row)
            if len(ids) == 1 and len(nm) == 1:
                out.add((next(iter(nm)), next(iter(ids)), "row"))
    body = a.find("body")
    text = text_of(body) if body is not None else ""
    for rx in (PA.CLONE, PA.ACCESSION):
        for m in rx.finditer(text):
            tail = text[m.end():m.end() + ID_WINDOW]
            g = ENSG.search(tail)
            if g and not PA.names_in(tail[:g.start()]):
                out.add((m.group(1), g.group(1), "text"))
    return sorted(out)


def read_article(unit, a):
    body = a.find("body")
    whole = " ".join(text_of(x) for x in (a.find("front"), body, a.find("back")) if x is not None)
    names = {}
    for n, k in PA.names_in(whole).items():
        names[n] = (k, len(re.findall(re.escape(n) + r"(?![\w.])", whole)))
    prim = []
    for tw in a.iter("table-wrap"):
        prim += [(lab, f, r, "row") for lab, f, r in primers_in_table(tw)]
    if body is not None:
        for p in body.iter("p"):
            if p.find(".//table") is not None:
                continue
            prim += [(lab, f, r, "text") for lab, f, r in primers_in_text(text_of(p))]
    coef = []
    for tw in a.iter("table-wrap"):
        c = coefficients_in_table(tw)
        if len(c) >= 2:
            coef += [(lab, v, "row") for lab, v in c]
    if not coef and body is not None:
        coef = [(lab, v, "text") for lab, v in coefficients_in_text(text_of(body))]
    if not coef:
        ab = a.find("front")
        if ab is not None:
            coef = [(lab, v, "text") for lab, v in coefficients_in_text(text_of(ab))]
    return dict(names=names, primers=prim, ids=printed_ids(a), statements=statements_in(a), coef=coef)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--half", default="open", choices=("open", "sealed", "both"))
    args = ap.parse_args(argv)
    papers = {r["pmcid"]: r for r in csv.DictReader(open(P.tables("papers.tsv")), delimiter="\t") if r["pmcid"]}
    stored = stored_articles()
    out = {k: [] for k in ("text_names", "printed_ids", "primers", "statements", "coefficients", "texts")}
    done = set()
    for f in stored_files():
        for pid, a in _articles_of(f):
            r = papers.get(pid)
            if r is None or (args.half != "both" and r["fold"] != args.half) or pid in done or stored.get(pid) != f:
                continue
            done.add(pid)
            u = r["unit"]
            got = read_article(u, a)
            out["texts"].append(dict(unit=u, pmcid=pid, file=os.path.relpath(f, P.raw()), body=int(a.find("body") is not None),
                                     n_primers=len(got["primers"]), n_ids=len(got["ids"]), n_coef=len(got["coef"])))
            out["text_names"] += [dict(unit=u, name=n, kind=k, n=c) for n, (k, c) in sorted(got["names"].items())]
            out["printed_ids"] += [dict(unit=u, name=n, gene_id=g, where=w) for n, g, w in got["ids"]]
            out["primers"] += [dict(unit=u, label=lab, label_kind=label_kind(lab), forward=fw, reverse=rv, where=w)
                               for lab, fw, rv, w in got["primers"]]
            out["statements"] += [dict(unit=u, kind=k, value=v, context=c.replace("\t", " ")) for k, v, c in got["statements"]]
            out["coefficients"] += [dict(unit=u, label=lab, label_kind=label_kind(lab), coefficient=v, where=w)
                                    for lab, v, w in got["coef"]]
    cols = dict(text_names=["unit", "name", "kind", "n"], printed_ids=["unit", "name", "gene_id", "where"],
                primers=["unit", "label", "label_kind", "forward", "reverse", "where"],
                statements=["unit", "kind", "value", "context"],
                coefficients=["unit", "label", "label_kind", "coefficient", "where"],
                texts=["unit", "pmcid", "file", "body", "n_primers", "n_ids", "n_coef"])
    for k, rows in out.items():
        path = P.ensure(P.tables(f"{k}.tsv" if args.half == "open" else f"{k}_{args.half}.tsv"))
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols[k], delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        print(k, len(rows))


if __name__ == "__main__":
    sys.exit(main())
