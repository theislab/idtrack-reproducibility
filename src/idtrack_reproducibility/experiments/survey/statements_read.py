"""Contradicted statements read by hand: a seeded sample of the census's checks in which a deposit states an Ensembl or
GENCODE release outright and its gene list, dated by overlap, does not hold it, each read in the stored text of the
series and judged by a rule written first (docs/experiments/survey.md, "Contradicted statements read by hand").

    python -m idtrack_reproducibility.experiments.survey.statements_read sheet --out <file> [--texts <file>]

The rule, fixed before any statement was read:

- **The population.** The census's checks of a whole list against a release its series states
  (`survey.analysis.validation_checks` over the whole lists dated by overlap, GRCh37's frozen lists apart, as the
  census's analysis makes them), scored (the stated release is at most the target release) and not of a vendor's
  reference (no text of the statement is a vendor's package: `reference` `release:<r>`, the census's
  `validation_overlap.other_references`), whose list's band does not hold the stated release (`held` false). One check
  is one list and one stated release. Their counts (checks, checks held, series) are checked against the census's
  analysis and the step stops where they differ.
- **The draw.** `N` (100) checks, drawn by `random.Random(SEED)` (`SEED` 20261214) from the population sorted by
  series, list and stated release, then listed in that order. Every check drawn is read; none is replaced.
- **What is read for each.** The stored head of the series' SOFT file in the survey's store (the series record and its
  samples' records), the lines of the fields the census's patterns read (`stated.FIELDS`) in the record and field where
  the statement was found (the census's evidence, `records/census/stated.jsonl`: record, field, matched text), whole;
  the list's dating by overlap (its band, by its ids and by its names, and the counts of its ids at the stated release
  and at the band's newest); the other releases the series states for the list's organism, and whether the list's band
  holds one of them; what the series states for other organisms; and every line of the series and its samples that
  names Ensembl, GENCODE, an assembly, a reference package, Cell Ranger, a GTF file, an annotation, a genome or a
  reference (`CONTEXT`); and every line of the record of the list's own sample (the sample whose accession the list's
  stored name carries, else the series), whole, so that the statement's record and the list's can be told apart. `sentence` gives the sentence of that text which holds
  the matched words.
- **The classes** (`CLASSES`), decided by these questions in this order, the first answered "no" giving the class:
  (1) do the matched words state an Ensembl or GENCODE release (else `misread`: what the pattern read is a version or
  number of something else); (2) is the release stated for the annotation of the list's organism (else
  `other_organism`); (3) is it stated for the gene expression data the list belongs to (else `other_data`: another
  assay or data type of the series, such as accessible chromatin, immune receptors, spatial or bulk data); (4) is it
  stated for the step that made the gene list, the annotation the counts were made with (else `other_step`: another
  step such as a later reannotation, RNA velocity, a variant or peak annotation, or a tool's own version); (5) is it
  stated for the samples whose list this is (else `other_samples`: the series states another release for these
  samples, or this one for others). A statement that passes all five is `stated_for_this_list`: the deposit states an
  Ensembl or GENCODE release for this list's annotation and the list is not of that release. Where the stored text
  cannot answer a question, the check is `undecided`, with the question it stops at.
- **What is stored and reported.** The judgements, one line per check drawn (series, list, stated release, class, one
  line of reason), are kept in the repository (`paper/after/contradicted_statements_judged.tsv`); the table of the
  analysis (`paper/after/part12_statements.py`) joins them with each check's record (the stated release as read, the
  matched words, the dated range, the sentence) and reports the counts per class.
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import random
import re

from idtrack_reproducibility.experiments.survey import analysis as AN
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import pilot as P
from idtrack_reproducibility.experiments.survey import stated as ST
from idtrack_reproducibility.experiments.survey import store as S

SEED = 20261214
N = 100
CLASSES = ("stated_for_this_list", "misread", "other_organism", "other_data", "other_step", "other_samples",
           "undecided")
"""The classes of a judged check, in the order of the rule's questions (module docstring)."""
COLUMNS = ("series", "list", "organism", "stated", "matched", "record", "field", "band_lo", "band_hi", "ids_band",
           "names_band", "ids_at_stated", "ids_at_newest", "ids_n", "other_stated", "other_stated_held",
           "other_organisms", "sentence")
"""The columns of a check drawn, as the sheet and the analysis' table write them."""
CONTEXT = re.compile(r"ensembl|gencode|grc[hm]|refdata|cell ?ranger|\bgtf\b|annotation|genome|reference",
                     re.IGNORECASE)
"""The lines of a series read beside the statement: those that name Ensembl, GENCODE, an assembly, a reference
package, Cell Ranger, a GTF file, an annotation, a genome or a reference."""
SENTENCE_END = re.compile(r"(?<=[.;!?])\s+(?=[A-Z(\[])")


def population() -> list[dict]:
    """The contradicted checks of releases stated outright (module docstring), with the census's counts checked."""
    series_by = AN.last_by(AN.rows("series.jsonl"), "accession")
    stated_by = AN.last_by(AN.rows("stated.jsonl"), "accession")
    ov = [d for d in AN.overlap_datings() if d["series"] in series_by and AN.whole(d) and not AN.grch37_frozen(d)]
    checks = AN.validation_checks(ov, stated_by)
    other = [c for c in checks if c["held"] is not None and not c["reference"].startswith("vendor:")]
    got = dict(k=sum(1 for c in other if c["held"]), n=len(other), series=len({c["series"] for c in other}))
    want = _census(CE)
    if want is not None and want != got:
        raise SystemExit(f"statements_read: the checks made again ({got}) are not the census's ({want})")
    return sorted((c for c in other if not c["held"]), key=lambda c: (c["series"], c["list"], c["stated"]))


def _census(CE) -> dict | None:
    import glob

    files = sorted(f for f in glob.glob(CE.rec("analysis_idtrack-*.json")) if not f.endswith("_sealed.json"))
    if not files:
        return None
    with open(files[-1]) as fh:
        lh = json.load(fh)["validation_overlap"]["other_references"]["lists_held"]
    return dict(k=lh["k"], n=lh["n"], series=lh["series"])


def draw(pop: list[dict] | None = None) -> list[dict]:
    """`N` checks of the population drawn by `SEED`, in the population's order."""
    pop = population() if pop is None else pop
    pick = random.Random(SEED).sample(pop, min(N, len(pop)))
    return sorted(pick, key=lambda c: (c["series"], c["list"], c["stated"]))


def soft_lines(series: str) -> list[tuple[str, str, str]]:
    """[(field, record, text)] of the stored head of a series' SOFT file (`stated.soft_text`)."""
    store = S.Store()
    name = f"{series}/{series}_family.soft.gz"
    name = name if store.has(name) else P.soft_name(series)
    return ST.soft_text(store.read(name))[0]


def sentence(text: str, words: str) -> str:
    """The sentence of `text` that holds `words` (case ignored), else the text."""
    low = words.lower()
    for s in SENTENCE_END.split(text):
        if low in s.lower():
            return s.strip()
    return text.strip()


def sheet(picked: list[dict] | None = None) -> tuple[list[dict], dict]:
    """(one row per check drawn, {(series, list, stated): the whole texts of the record and field read}) (module
    docstring, "What is read for each")."""
    picked = draw() if picked is None else picked
    stated_by = AN.last_by(AN.rows("stated.jsonl"), "accession")
    dated = {(d["list"], d["organism"]): d for d in AN.overlap_datings()}
    rows, texts = [], {}
    for c in picked:
        st = stated_by[c["series"]]
        rel = AN.stated_releases_of(st, c["organism"])
        ev = rel[str(c["stated"])]
        e0 = ev[0]
        lines = soft_lines(c["series"])
        whole = [t for f, w, t in lines if f == e0["field"] and w == e0["record"] and e0["text"].lower() in t.lower()]
        d = dated[(c["list"], c["organism"])]
        band = AN.list_band(d)
        others = sorted(int(r) for r in rel if int(r) != c["stated"])
        newest = max(d.get("ids_band") or [0]) or ""
        counts = d.get("ids_counts") or {}
        row = dict(series=c["series"], list=c["list"], organism=c["organism"], stated=c["stated"],
                   matched="; ".join(dict.fromkeys(e["text"] for e in ev)), record=e0["record"], field=e0["field"],
                   band_lo=band[0], band_hi=band[-1],
                   ids_band="-".join(map(str, _ends(d.get("ids_band")))),
                   names_band="-".join(map(str, _ends(d.get("symbols_band")))),
                   ids_at_stated=counts.get(str(c["stated"]), ""), ids_at_newest=counts.get(str(newest), ""),
                   ids_n=d.get("ids_n") or "", other_stated=" ".join(map(str, others)),
                   other_stated_held=int(any(band[0] <= r <= band[-1] for r in others)),
                   other_organisms=" ".join(sorted(o for o in (st.get("releases") or {}) if o != c["organism"])),
                   sentence=sentence(whole[0], e0["text"]) if whole else "")
        rows.append(row)
        texts[(c["series"], c["list"], c["stated"])] = dict(
            evidence=ev, lines=whole, other_stated={r: v for r, v in rel.items() if int(r) != c["stated"]},
            context=[(f, w, t) for f, w, t in lines if CONTEXT.search(t)],
            own=[(f, t) for f, w, t in lines if w == own_record(c)])
    return rows, texts


def own_record(check: dict) -> str:
    """The record of a list's own sample: the first sample accession in the list's stored name, else its series."""
    m = re.search(r"GSM\d+", check["list"])
    return m.group(0) if m else check["series"]


def _ends(band) -> list[int]:
    return [min(band), max(band)] if band else []


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="step", required=True)
    p = sub.add_parser("sheet", help="the checks drawn, with what is read for each")
    p.add_argument("--out", required=True, help="the sheet (a table separated by tabs)")
    p.add_argument("--texts", default=None, help="the whole texts read, as JSON")
    a = ap.parse_args(argv)
    rows, texts = sheet()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    with open(a.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    if a.texts:
        with open(a.texts, "w") as fh:
            json.dump([dict(series=k[0], list=k[1], stated=k[2], **v) for k, v in texts.items()], fh, indent=1)
    print(len(rows), "checks drawn;", collections.Counter(r["organism"] for r in rows))


if __name__ == "__main__":
    main()
