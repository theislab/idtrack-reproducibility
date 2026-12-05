"""The end-to-end case: published prognostic signatures written in clone-based or accession-based names, computed again
on the cohort they were trained on, as the public hub serves it today, by every route.

Usage:
  python -m idtrack_reproducibility.experiments.uc_lncrna.signatures choose [--half sealed]
  python -m idtrack_reproducibility.experiments.uc_lncrna.signatures routes [--half sealed]
  python -m idtrack_reproducibility.experiments.uc_lncrna.signatures compute --label <version> [--half sealed]

Each half of the fold is chosen and computed apart, by the same rules: the open half's files are named below; the
sealed half's carry `_sealed` before the extension (`signature_choice_sealed.tsv`, `signatures/routes_sealed.tsv`,
`signatures/<label>/scores_sealed.tsv`, ...), its papers' texts read by `fulltext --half sealed`.

- `choose` (no IDTrack; fixed before any score was computed): among the half's papers whose full text prints a
  risk score as coefficients (`tables/coefficients.tsv`: at least `MIN_TERMS` terms, at least one a clone-based or
  accession-based name; a term is a label that some release's gene table or HGNC's current set holds, so that a
  table's other rows are not read as terms), those whose text names one TCGA project by its code (`TCGA_PROJECTS`,
  the most named code with at least two mentions) are ordered by Europe PMC's citation count (then by unit); the
  first `TAKE` are taken (stratum `cited`), and the first `TAKE_CLONE` of those with a clone-based term (stratum
  `clone`: names of GENCODE 22 and before, which the matrix's GENCODE 36 no longer writes). The rule's reading of the
  terms serves the choice alone. Writes `tables/signature_choice.tsv` (`rank`, `unit`, `project`, `stratum`, and the
  rule's counts that set it, `terms`, `named_terms`, `clone_terms`; `cited`, `year`, `title`) and
  `tables/signature_terms.tsv` (`unit`, `label`, `label_kind` (`fulltext.label_kind`), `coefficient`): the terms of
  each chosen signature as its paper prints them, from `published.tsv` (`readings.paper_terms`); it stops, the
  choice written, when a chosen signature has no row there yet, so that every later step asks and scores the
  paper's own terms.
- `routes` (no IDTrack): each term read by the routes of `routes.py`, with the GDC hub's matrix (GENCODE 36, Ensembl
  102) as the target instead of the target release: `exact_v36` (the term among the matrix's own gene names, the usual
  way), `hgnc` (HGNC's current id, joined by id), `two_line`, the archive routes (`stated`, `era`, `newest`, `by_hand`,
  `release_aware`) walked to 102. Writes `signatures/routes.tsv`.
- `compute`: with IDTrack's answers to the terms at 102 (`answers --questions signatures/questions.tsv --target 102
  --out signatures/<label>/idtrack.tsv`), per signature and route: how many terms find one row of the matrix, and,
  where every term does (the signature can be computed as published) and also on the terms found (as a reader who
  drops what is missing would), the risk score (the sum of coefficient times log2(FPKM + 1)) on the primary tumours,
  one per patient, and its association with overall survival: Cox's hazard ratio per standard deviation and for the
  high against the low half (median split), with the log-rank test. A signature whose paper prints no coefficient
  for a term has its terms counted and no score, with the reason in `unscored` (`unscored()`). Writes
  `signatures/<label>/scores.tsv`.

The published value each computation is compared with (the hazard ratio of the high-risk group in the training
cohort, as the paper prints it) is read from each paper by hand into `published.tsv` of this package (its checksum in
the document), with the sentence it was read from.
"""
import argparse
import collections
import csv
import gzip
import os
import re
import sys

from idtrack_reproducibility.experiments.uc_lncrna import fulltext as FT
from idtrack_reproducibility.experiments.uc_lncrna import paths as P
from idtrack_reproducibility.experiments.uc_lncrna import readings as RD
from idtrack_reproducibility.experiments.uc_lncrna import truth as T

MIN_TERMS = 3
TAKE = 12  # the most cited signatures
TAKE_CLONE = 8  # the most cited signatures with a clone-based term (the names of GENCODE 22 and before)
MATRIX_RELEASE = 102  # GENCODE 36, the GDC's harmonized annotation
# The 33 projects of The Cancer Genome Atlas, by the codes TCGA itself gives them.
TCGA_PROJECTS = ("ACC", "BLCA", "BRCA", "CESC", "CHOL", "COAD", "DLBC", "ESCA", "GBM", "HNSC", "KICH", "KIRC", "KIRP",
                 "LAML", "LGG", "LIHC", "LUAD", "LUSC", "MESO", "OV", "PAAD", "PCPG", "PRAD", "READ", "SARC", "SKCM",
                 "STAD", "TGCT", "THCA", "THYM", "UCEC", "UCS", "UVM")
# TCGA's study names (with the words papers use for them), to read the cohort from a paper's title.
TCGA_STUDIES = {
    "ACC": r"adrenocortical", "BLCA": r"bladder|urothelial", "BRCA": r"breast", "CESC": r"cervical",
    "CHOL": r"cholangiocarcinoma|bile duct", "COAD": r"\bcolon\b|colorectal",
    "DLBC": r"diffuse large b", "ESCA": r"esophageal|oesophageal", "GBM": r"glioblastoma",
    "HNSC": r"head and neck", "KICH": r"chromophobe", "KIRC": r"clear cell renal|renal clear cell|kidney renal clear",
    "KIRP": r"papillary renal|renal papillary|kidney renal papillary", "LAML": r"acute myeloid",
    "LGG": r"lower[- ]grade glioma", "LIHC": r"hepatocellular|liver cancer|liver hepatocellular",
    "LUAD": r"lung adenocarcinoma", "LUSC": r"lung squamous", "MESO": r"mesothelioma", "OV": r"ovarian",
    "PAAD": r"pancreatic", "PCPG": r"pheochromocytoma|paraganglioma", "PRAD": r"prostate", "READ": r"\brectal\b|\brectum\b|colorectal",
    "SARC": r"sarcoma", "SKCM": r"melanoma", "STAD": r"gastric|stomach", "TGCT": r"testicular germ",
    "THCA": r"thyroid", "THYM": r"thymoma", "UCEC": r"endometrial|uterine corpus", "UCS": r"uterine carcinosarcoma",
    "UVM": r"uveal melanoma"}
CODE = re.compile(r"(?<![A-Za-z0-9])(?:TCGA[-_ ])?(" + "|".join(TCGA_PROJECTS) + r")(?![A-Za-z0-9])")


def project_of_title(title):
    """The one TCGA project whose study name the title holds (none, or several: empty)."""
    hits = {p for p, rx in TCGA_STUDIES.items() if re.search(rx, title, re.I)}
    if "SKCM" in hits and "UVM" in hits:
        hits.discard("SKCM")
    return next(iter(hits)) if len(hits) == 1 else ""


def project_of(text):
    c = collections.Counter(m.group(1) for m in CODE.finditer(text))
    if "TCGA" not in text and "Cancer Genome Atlas" not in text:
        return ""
    # READ and OV are also English words: counted only in their TCGA-prefixed form
    for w in ("READ", "OV"):
        c[w] = len(re.findall(rf"TCGA[-_ ]{w}(?![A-Za-z0-9])", text))
    if not c:
        return ""
    (best, n), *rest = c.most_common()
    if n < 2 or (rest and rest[0][1] == n):
        return ""
    return best


def suffix(half):
    """The files of a half: the open half's as named, the sealed half's with `_sealed`."""
    return "" if half == "open" else f"_{half}"


def choose(half="open"):
    from idtrack_reproducibility.experiments.uc_lncrna import names as N
    from idtrack_reproducibility.experiments.uc_lncrna import routes as R
    sx = suffix(half)
    papers = {r["unit"]: r for r in T.read("papers.tsv") if r["fold"] == half}
    coef = [r for r in T.read(f"coefficients{sx}.tsv") if r["unit"] in papers]
    tables, hg = N.Tables({r["label"] for r in coef}), R.Hgnc()
    terms = collections.defaultdict(list)
    for r in coef:
        if hg(r["label"]) or any(tables.genes(r["label"], x) or tables.genes(r["label"], x, "other")
                                 for x in tables.releases):
            terms[r["unit"]].append(r)
    cand = [u for u, ts in terms.items() if len(ts) >= MIN_TERMS and any(t["label_kind"] != "other" for t in ts)]
    stored = FT.stored_articles(whole=True)
    texts = {}
    for u in cand:
        pid = papers[u]["pmcid"]
        if pid in stored:
            for p, a in FT._articles_of(stored[pid]):
                if p == pid:
                    texts[u] = FT.text_of(a)
    rows = []
    for u in cand:
        proj = project_of_title(papers[u]["title"])
        if not proj or proj != project_of(texts.get(u, "")):
            continue
        p = papers[u]
        rows.append(dict(unit=u, project=proj, terms=len(terms[u]),
                         named_terms=sum(t["label_kind"] != "other" for t in terms[u]),
                         clone_terms=sum(t["label_kind"] == "clone" for t in terms[u]), cited=int(p["cited"] or 0),
                         year=p["year"], title=p["title"]))
    rows.sort(key=lambda r: (-r["cited"], r["unit"]))
    for i, r in enumerate(rows, 1):
        r["rank"] = i
    top = {r["unit"] for r in rows[:TAKE]}
    clone = {r["unit"] for r in [x for x in rows if x["clone_terms"]][:TAKE_CLONE]}
    take = []
    for r in rows:
        if r["unit"] in top or r["unit"] in clone:
            take.append(dict(r, stratum="|".join(x for x, s in (("cited", top), ("clone", clone)) if r["unit"] in s)))
    cols = ["rank", "unit", "project", "stratum", "terms", "named_terms", "clone_terms", "cited", "year", "title"]
    T.write(f"signature_choice{sx}.tsv", take, cols)
    T.write(f"signature_candidates{sx}.tsv", rows, [c for c in cols if c != "stratum"])
    published = RD.published()
    T.write(f"signature_terms{sx}.tsv", RD.paper_terms(take, published), ["unit", "label", "label_kind", "coefficient"])
    print(len(cand), "candidates;", len(rows), "with one TCGA project; taken", len(take))
    for r in take:
        print(r["rank"], r["unit"], r["project"], r["stratum"], r["terms"], r["clone_terms"], r["cited"], r["year"],
              r["title"][:80])
    missing = RD.unread(take, published)
    if missing:
        raise SystemExit(f"published.tsv holds no row of the chosen signatures {', '.join(missing)}: read their terms "
                         "from their texts (readings export) first")


def probemap():
    """{gene id without version: (versioned id, gene name)} of the hub's GENCODE 36 gene map."""
    out = {}
    with open(P.raw("xena", "gencode.v36.annotation.gtf.gene.probemap")) as fh:
        next(fh)
        for line in fh:
            c = line.rstrip("\n").split("\t")
            out[c[0].split(".")[0]] = (c[0], c[1])
    return out


def routes(half="open"):
    from idtrack_reproducibility.experiments.uc_lncrna import names as N
    from idtrack_reproducibility.experiments.uc_lncrna import routes as R
    from idtrack_reproducibility.experiments.uc_lncrna import names as N0
    sx = suffix(half)
    terms = T.read(f"signature_terms{sx}.tsv")
    qrows = {(q["unit"], q["name"]): q for q in T.read("questions.tsv")}
    papers = {r["unit"]: r for r in T.read("papers.tsv")}
    stated_of = {r["unit"]: r["stated_release"] for r in T.read("statements_by_paper.tsv")}
    dates = N0.release_dates()
    pm = probemap()
    by_name = collections.defaultdict(set)
    for g, (_, n) in pm.items():
        by_name[n].add(g)
    tables = N.Tables({t["label"] for t in terms} | {q[1] for q in qrows})
    walk = N.Walk(targets=(MATRIX_RELEASE, P.SNAPSHOT))
    hg = R.Hgnc()
    hand = {}
    names_of = collections.defaultdict(set)
    for (u, n) in qrows:
        names_of[u].add(n)
    out, questions = [], []
    for t in terms:
        u, n = t["unit"], t["label"]
        stated = int(stated_of[u]) if stated_of.get(u) else None
        era = N0.era_release(papers[u]["first_published"], dates)
        if u not in hand:
            hand[u] = R.by_hand(tables, names_of[u] | {x["label"] for x in terms if x["unit"] == u})[0]
        ex = by_name.get(n, set())
        out.append(R.answer_row(u, n, "exact_v36", MATRIX_RELEASE, ex, "same", bool(ex)))
        h = hg(n)
        out.append(R.answer_row(u, n, "hgnc", "", h, "same", bool(h)))
        out.append(R.answer_row(u, n, "two_line", "", h or ex, "same", bool(h or ex)))
        hold = tables.holders(n)
        for route, rel in (("stated", stated), ("era", era), ("newest", hold[-1] if hold else None),
                           ("by_hand", hand[u]), ("release_aware", stated or hand[u])):
            got, tier, read = R.read_at(tables, walk, n, rel, MATRIX_RELEASE)
            out.append(R.answer_row(u, n, route, rel, got, tier, read))
        questions.append(dict(unit=u, name=n, stated_release=stated or "", era_release=era or ""))
    T.write_to(P.store("signatures", f"routes{sx}.tsv"), out, list(R.COLUMNS))
    T.write_to(P.store("signatures", f"questions{sx}.tsv"), questions, ["unit", "name", "stated_release",
                                                                        "era_release"])
    print(len(out), "answers")


def matrix(project, want):
    """({gene id without version: {sample: value}}, samples) of the hub's FPKM matrix, for the genes asked."""
    path = P.raw("xena", f"TCGA-{project}.star_fpkm.tsv.gz")
    out = {}
    with gzip.open(path, "rt") as fh:
        head = next(fh).rstrip("\n").split("\t")[1:]
        for line in fh:
            g = line[: line.index("\t")].split(".")[0]
            if g in want:
                out[g] = dict(zip(head, map(float, line.rstrip("\n").split("\t")[1:])))
    return out, head


def survival_table(project):
    path = P.raw("xena", f"TCGA-{project}.survival.tsv.gz")
    out = {}
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            out[r["sample"]] = (float(r["OS.time"]), float(r["OS"]), r["_PATIENT"])
    return out


def primary_one_per_patient(samples, surv):
    """The primary-tumour samples (TCGA sample type 01), the first by barcode of each patient, with survival."""
    best = {}
    for s in sorted(samples):
        if len(s) >= 15 and s[13:15] == "01" and s in surv and surv[s][0] == surv[s][0]:
            best.setdefault(surv[s][2], s)
    return sorted(best.values())


def unscored(terms):
    """Why a signature's score is not computed, from its terms' content: `coefficient not printed` where the paper
    prints no coefficient for a term (its terms are still counted as each route finds them); empty otherwise."""
    return "coefficient not printed" if any(t["coefficient"] == "" for t in terms) else ""


def compute(label, half="open"):
    import numpy as np
    from idtrack_reproducibility.experiments.uc_lncrna import survival as SU
    sx = suffix(half)
    choice = T.read(f"signature_choice{sx}.tsv")
    terms = collections.defaultdict(list)
    for t in T.read(f"signature_terms{sx}.tsv"):
        terms[t["unit"]].append(t)
    ans = collections.defaultdict(dict)
    for r in T.read_tsv_path(P.store("signatures", f"routes{sx}.tsv")) + T.read_tsv_path(
            P.signatures(label, f"idtrack{sx}.tsv")):
        ans[(r["unit"], r["name"])][r["route"]] = r
    routes_ = ["exact_v36", "hgnc", "two_line", "stated", "era", "newest", "by_hand", "release_aware",
               "idtrack_undated", "idtrack_recorded", "idtrack_self_dated", "idtrack_given", "idtrack_era"]
    pm = probemap()
    out = []
    for c in choice:
        u, proj = c["unit"], c["project"]
        mpath = P.raw("xena", f"TCGA-{proj}.star_fpkm.tsv.gz")
        if not os.path.exists(mpath):
            continue
        want = set()
        for t in terms[u]:
            for rt in routes_:
                a = ans[(u, t["label"])].get(rt, {}).get("answer", "")
                want |= set(filter(None, a.split("|")))
        mat, samples = matrix(proj, want)
        surv = survival_table(proj)
        keep = primary_one_per_patient(samples, surv)
        tm = np.array([surv[s][0] for s in keep])
        ev = np.array([surv[s][1] for s in keep])
        for rt in routes_:
            found, missing, rows = [], [], []
            for t in terms[u]:
                a = ans[(u, t["label"])].get(rt, {})
                genes = [g for g in filter(None, a.get("answer", "").split("|")) if g in mat]
                if len(genes) == 1:
                    found.append((t, genes[0]))
                else:
                    missing.append(t["label"])
            row = dict(unit=u, fold=half, project=proj, route=rt, terms=len(terms[u]), found=len(found),
                       missing="|".join(missing), complete=int(not missing), patients=len(keep),
                       events=int(ev.sum()), unscored=unscored(terms[u]))
            if found and not row["unscored"]:
                score = np.zeros(len(keep))
                for t, g in found:
                    score += float(t["coefficient"]) * np.array([mat[g][s] for s in keep])
                if np.std(score) > 0:
                    z = (score - score.mean()) / score.std()
                    cx = SU.cox1(tm, ev, z)
                    hi = (score > np.median(score)).astype(float)
                    cm = SU.cox1(tm, ev, hi)
                    lr = SU.logrank(tm, ev, hi)
                    row.update(hr_sd=round(cx["hr"], 3), hr_sd_lo=round(cx["lo"], 3), hr_sd_hi=round(cx["hi"], 3),
                               p_sd=cx["p"], hr_median=round(cm["hr"], 3), hr_median_lo=round(cm["lo"], 3),
                               hr_median_hi=round(cm["hi"], 3), p_logrank=lr["p"])
            row["genes"] = "|".join(g for _, g in found)
            row["gene_names_v36"] = "|".join(pm.get(g, ("", ""))[1] for _, g in found)
            out.append(row)
    cols = ["unit", "fold", "project", "route", "terms", "found", "complete", "missing", "patients", "events",
            "unscored", "hr_sd", "hr_sd_lo", "hr_sd_hi", "p_sd", "hr_median", "hr_median_lo", "hr_median_hi",
            "p_logrank", "genes", "gene_names_v36"]
    T.write_to(P.signatures(label, f"scores{sx}.tsv"), out, cols)
    print(len(out), "rows")


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="what", required=True)
    for what in ("choose", "routes", "compute"):
        c = sub.add_parser(what)
        c.add_argument("--half", default="open", choices=("open", "sealed"))
        if what == "compute":
            c.add_argument("--label", required=True)
    args = ap.parse_args(argv)
    if args.what == "choose":
        choose(args.half)
    elif args.what == "routes":
        routes(args.half)
    else:
        compute(args.label, args.half)


if __name__ == "__main__":
    sys.exit(main())
