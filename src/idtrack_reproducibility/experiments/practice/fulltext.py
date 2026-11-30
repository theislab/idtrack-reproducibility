"""The full texts and the reading packets (docs/experiments/practice.md, "The reading").

    python -m idtrack_reproducibility.experiments.practice.fulltext fetch --day <day> --per-year <n> [--from <k>]
    python -m idtrack_reproducibility.experiments.practice.fulltext fetch --from-readings
    python -m idtrack_reproducibility.experiments.practice.fulltext packets

`fetch` asks Europe PMC for the full text (JATS XML) of the first `n` articles of each year's order of reading
(`frame.order`), from position `k` (how the reading advances), or, with `--from-readings`, of every article the
readings name (how the store is made again); an article already stored is not asked again. `packets` cuts every stored text into
its sections (`sections`) and writes, per article, `records/packets/<PMCID>.md` (the title, the abstract, the data and
code availability, every section whose heading names methods, data or analysis, and, from the other sections, the
sentences that `MARK` matches) and `records/packets.jsonl` (the accessions and code addresses found, the words of the
methods). A packet is an aid to the reader; the codebook decides what is read.
"""
import argparse
import json
import os
import re
import sys
import xml.etree.ElementTree as ET

from idtrack_reproducibility.experiments.practice import frame as FR
from idtrack_reproducibility.experiments.practice import store as S
from idtrack_reproducibility.experiments.survey import frame as SF

METHODS_HEAD = re.compile(r"method|material|procedure|experimental|data (?:collection|acquisition|processing|source)|"
                          r"dataset|data set|analys|preprocess|pre-process|integration|quality control|computational|"
                          r"bioinformatic|statistic|resource|star\b", re.I)
AVAIL_HEAD = re.compile(r"availab|accession|data and code|code and data|deposit", re.I)
MARK = re.compile(r"symbol|gene name|gene id|ensembl|gencode|refseq|annotation|refdata|cell ?ranger|reference genome|"
                  r"reference transcriptome|grch|hg19|hg38|mm10|mm39|grcm|common genes|shared genes|overlapping genes|"
                  r"intersect|union|merg|integrat|harmony|scvi|scanvi|scarches|seurat|scanpy|anndata|concat|biomart|"
                  r"hgnchelper|alias|ortholog|homolog|var_names|make\.unique|convert|kallisto|starsolo|alevin|salmon|"
                  r"cellxgene|census|zero", re.I)
ACCESSION = re.compile(r"\b(GSE\d{3,}|GSM\d{3,}|E-[A-Z]{4}-\d+|PRJ[EDN][A-Z]\d+|[SED]RP\d{5,}|[SED]RA\d{5,}|"
                       r"EGA[SD]\d{8,}|phs\d{6}|HRA\d{6}|CRA\d{6}|OMIX\d+|syn\d{6,})\b")
CODE_URL = re.compile(r"https?://(?:www\.)?(?:github\.com|gitlab\.com|zenodo\.org|bitbucket\.org|codeocean\.com)"
                      r"/[^\s<>\"')\]]+", re.I)
SENT = re.compile(r"(?<=[.!?])\s+(?=[A-Z(\[])")


def text_of(el):
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def parse(data):
    """The article: dict(title, abstract, sections=[(path of headings, kind, text)], links=[url])."""
    root = ET.fromstring(data)
    title = root.find(".//front//article-title")
    abstract = root.find(".//front//abstract")
    out = dict(title=text_of(title) if title is not None else "", abstract=text_of(abstract) if abstract is not None
               else "", sections=[], links=[])

    def walk(sec, path, part):
        head = sec.find("title")
        h = text_of(head) if head is not None else (sec.get("sec-type") or "")
        here = path + [h]
        own = []
        for child in sec:
            if child.tag == "sec":
                continue
            if child.tag == "title":
                continue
            own.append(text_of(child))
        if any(own):
            out["sections"].append((here, part, " ".join(x for x in own if x)))
        for child in sec.findall("sec"):
            walk(child, here, part)

    body = root.find("body")
    if body is not None:
        loose = [text_of(c) for c in body if c.tag != "sec"]
        if any(loose):
            out["sections"].append((["(body)"], "body", " ".join(x for x in loose if x)))
        for sec in body.findall("sec"):
            walk(sec, [], "body")
    back = root.find("back")
    if back is not None:
        for sec in back.iter("sec"):
            if sec in back.findall(".//sec/sec"):
                continue
            walk(sec, ["(back)"], "back")
        for n in back.iter("notes"):
            out["sections"].append((["(back notes)", n.get("notes-type") or ""], "back", text_of(n)))
    for fn in root.iter("fn-group"):
        out["sections"].append((["(footnotes)"], "back", text_of(fn)))
    for cm in root.iter("custom-meta"):
        out["sections"].append((["(meta)"], "front", text_of(cm)))
    for cap in root.iter("caption"):
        out["sections"].append((["(caption)"], "caption", text_of(cap)))
    for link in root.iter("ext-link"):
        href = link.get("{http://www.w3.org/1999/xlink}href") or text_of(link)
        out["links"].append(href)
    return out


def kind_of(path, part):
    heads = " / ".join(path)
    if AVAIL_HEAD.search(heads) or part == "front":
        return "availability"
    if METHODS_HEAD.search(heads):
        return "methods"
    return "other"


def packet(pmcid, meta, art):
    lines = [f"# {pmcid}: {art['title']}", "", f"{meta.get('journal')} {meta.get('year')}, doi {meta.get('doi')}", "",
             "## Abstract", "", art["abstract"], ""]
    methods_words, marked, everything = 0, [], []
    for path, part, text in art["sections"]:
        everything.append(text)
        k = kind_of(path, part)
        if k in ("availability", "methods"):
            if k == "methods":
                methods_words += len(text.split())
            lines += [f"## [{k}] {' / '.join(p for p in path if p)}", "", text, ""]
        else:
            for s in SENT.split(text):
                if MARK.search(s):
                    marked.append(f"- ({' / '.join(p for p in path if p)}) {s}")
    lines += ["## Marked sentences of the other sections", ""] + marked
    alltext = " ".join(everything + art["links"])
    acc = sorted(set(ACCESSION.findall(alltext)))
    code = sorted(set(u.rstrip(".,;") for u in CODE_URL.findall(alltext)))
    lines += ["", "## Found", "", f"accessions: {', '.join(acc) or 'none'}", f"code: {', '.join(code) or 'none'}"]
    return "\n".join(lines) + "\n", dict(pmcid=pmcid, accessions=acc, code=code, methods_words=methods_words,
                                          words=len(alltext.split()), n_sections=len(art["sections"]))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=("fetch", "packets"))
    ap.add_argument("--day", default="2026-11-30")
    ap.add_argument("--version", type=int, default=FR.VERSION, help="the frame's version (frame.VERSION)")
    ap.add_argument("--per-year", type=int, default=8)
    ap.add_argument("--from", dest="start", type=int, default=0)
    ap.add_argument("--years", default=None, help="comma-separated years (default: every year of the frame)")
    ap.add_argument("--from-readings", action="store_true",
                    help="fetch: every article the readings name (this package's two reading tables), not a head")
    a = ap.parse_args(argv)
    rec = S.records_root()
    with open(os.path.join(rec, f"order_{FR.tag(a.version)}{a.day}.json")) as fh:
        orders = json.load(fh)["orders"]
    frame = {r["pmcid"]: r for r in SF.read_jsonl(os.path.join(rec, f"frame_{FR.tag(a.version)}{a.day}.jsonl"))}
    if a.step == "fetch" and a.from_readings:
        f = S.Fetcher(log=print)
        for path in (S.READINGS, S.READINGS_V1):
            for r in SF.read_jsonl(path):
                got = f.fulltext(r["pmcid"])
                print(r["pmcid"], got.get("http_status"), got.get("bytes"), got.get("error") or "", flush=True)
        return 0
    if a.step == "fetch":
        f = S.Fetcher(log=print)
        years = [int(y) for y in a.years.split(",")] if a.years else FR.YEARS
        for y in years:
            for p in orders[str(y)][a.start:a.start + a.per_year]:
                r = f.fulltext(p)
                print(y, p, r.get("http_status"), r.get("bytes"), r.get("seconds"), r.get("error") or "", flush=True)
        return 0
    store = S.Store(S.raw_root())
    os.makedirs(os.path.join(rec, "packets"), exist_ok=True)
    rows = []
    for y in FR.YEARS:
        for pos, p in enumerate(orders[str(y)]):
            name = f"epmc/fulltext/{p}.xml"
            if not store.has(name):
                continue
            try:
                art = parse(store.read(name))
            except ET.ParseError as e:
                rows.append(dict(pmcid=p, year=y, position=pos, error=f"ParseError: {e}"))
                continue
            text, row = packet(p, frame[p], art)
            with open(os.path.join(rec, "packets", f"{p}.md"), "w") as fh:
                fh.write(text)
            rows.append(dict(row, year=y, position=pos))
    SF.write_jsonl(os.path.join(rec, "packets.jsonl"), rows)
    print(len(rows), "packets")
    return 0


if __name__ == "__main__":
    sys.exit(main())
