"""The readings by hand: which annotation each paper of a seeded sample used (the second reading of its methods), and
the published survival association of each chosen signature.

Usage:
  python -m idtrack_reproducibility.experiments.uc_lncrna.readings export
  python -m idtrack_reproducibility.experiments.uc_lncrna.readings agree

- `export` writes the texts a reader reads, under the store's `readings/`: `methods/<unit>.txt` (the methods
  sections, or the whole body where no section is marked as methods) of `SAMPLE` papers of the open half with a full
  text, drawn with `SEED` from the papers ordered by unit; `signatures/<unit>.txt` (the whole text, then its tables)
  of each chosen signature of both halves (`tables/signature_choice.tsv` and `signature_choice_sealed.tsv`).
- The reader fills two tables, kept in this package: `methods_reading.tsv` (`unit`, `annotation`: what the
  paper says it used to name its genes, as `gencode:<n>`, `ensembl:<n>`, `refseq`, `array:<platform>`,
  `tcga:<pipeline>` or `none`; `release`: the Ensembl release it implies, empty where it implies none; `quote`) and
  `published.tsv`, one row per chosen signature of both halves (`unit`, `cohort`, `training_is_tcga`, `split`,
  `endpoint`, `hr_kind` (`continuous`, `high_vs_low` or `continuous_multivariate`), `hr`, `hr_lo`, `hr_hi`, `p`,
  `km_p`, `direction`, `expression`, `annotation`, `n_terms`, `terms` (`label:coefficient`, `;`-joined, as printed),
  `quote`, `notes`; a value the paper does not print in its text or tables is left empty).
- `agree` compares the first reading (`truth.stated`, the rules on the methods' words) with the second, per paper, and
  writes `tables/methods_agreement.tsv` and its counts.
"""
import csv
import os
import random
import sys

from idtrack_reproducibility.experiments.uc_lncrna import fulltext as FT
from idtrack_reproducibility.experiments.uc_lncrna import paths as P
from idtrack_reproducibility.experiments.uc_lncrna import truth as T

SAMPLE = 60
SEED = 20261130
HERE = os.path.dirname(os.path.abspath(__file__))


def sample_units():
    papers = T.read("papers.tsv")
    stored = FT.stored_articles(whole=True)
    units = sorted(r["unit"] for r in papers if r["fold"] == "open" and r["pmcid"] in stored)
    return sorted(random.Random(SEED).sample(units, SAMPLE)), {r["unit"]: r for r in papers}, stored


def methods_text(a):
    import re
    body = a.find("body")
    secs = [s for s in body.iter("sec") if "method" in (s.get("sec-type") or "").lower()
            or re.search(r"method|material|data (?:collection|source|acquisition)|bioinformatic",
                         FT.text_of(s.find("title")) if s.find("title") is not None else "", re.I)]
    top = [s for s in secs if not any(s is not o and s in list(o.iter("sec")) for o in secs)]
    return "\n\n".join(FT.text_of(s) for s in top) if top else FT.text_of(body)


def signature_choices():
    """The chosen signatures of both halves: `tables/signature_choice.tsv`, then `signature_choice_sealed.tsv` where
    the sealed half's choice has run."""
    rows = T.read("signature_choice.tsv")
    if os.path.exists(P.tables("signature_choice_sealed.tsv")):
        rows += T.read("signature_choice_sealed.tsv")
    return rows


def published(path=None):
    """{unit: row} of `published.tsv` (this package's, or the one at `path`)."""
    with open(path or os.path.join(HERE, "published.tsv"), encoding="utf-8") as fh:
        return {r["unit"]: r for r in csv.DictReader(fh, delimiter="\t")}


def unread(choices, rows):
    """The chosen signatures (`choices`, rows with `unit`) that `published.tsv`'s `rows` ({unit: row}) do not hold, in
    the order chosen: each must be read from its text before its computation is set beside a published value."""
    return [c["unit"] for c in choices if c["unit"] not in rows]


def paper_terms(choices, rows):
    """The terms of the chosen signatures as their papers print them, from `published.tsv`'s `rows` ({unit: row}):
    one dict per term (`unit`, `label`, `label_kind` by `fulltext.label_kind`, `coefficient` as printed, empty where
    the paper prints none), in the paper's order; the chosen signatures without a row are left out (`unread`)."""
    out = []
    for c in choices:
        r = rows.get(c["unit"])
        for t in (r["terms"].split(";") if r else []):
            label, coefficient = t.rsplit(":", 1)
            out.append(dict(unit=c["unit"], label=label, label_kind=FT.label_kind(label), coefficient=coefficient))
    return out


def export():
    units, papers, stored = sample_units()
    for u in units:
        pid = papers[u]["pmcid"]
        for p, a in FT._articles_of(stored[pid]):
            if p == pid:
                path = P.ensure(P.store("readings", "methods", u.replace(":", "_") + ".txt"))
                with open(path, "w") as fh:
                    fh.write(f"{u} {pid} {papers[u]['first_published']}\n{papers[u]['title']}\n\n{methods_text(a)}\n")
    for c in signature_choices():
        pid = papers[c["unit"]]["pmcid"]
        for p, a in FT._articles_of(stored[pid]):
            if p == pid:
                path = P.ensure(P.store("readings", "signatures", c["unit"].replace(":", "_") + ".txt"))
                parts = [FT.text_of(x) for x in (a.find("front"), a.find("body"), a.find("back")) if x is not None]
                tables = []
                for tw in a.iter("table-wrap"):
                    head, rows = FT.table_rows(tw)
                    tables.append("\n".join(" | ".join(r) for r in head + rows))
                with open(path, "w") as fh:
                    fh.write(f"{c['unit']} {pid} {papers[c['unit']]['first_published']} cohort by rule: {c['project']}\n"
                             + "\n\n".join(parts) + "\n\nTABLES\n\n" + "\n\n".join(tables) + "\n")
    print(len(units), "methods texts;", "signature texts written")


def agree():
    first = {r["unit"]: r for r in T.read("statements_by_paper.tsv")}
    second = list(csv.DictReader(open(os.path.join(HERE, "methods_reading.tsv")), delimiter="\t"))
    rows = []
    for r in second:
        a = first.get(r["unit"], {}).get("stated_release", "")
        b = r["release"]
        rows.append(dict(unit=r["unit"], first=a, second=b, annotation=r["annotation"],
                         agree=int(a == b), both_state=int(bool(a) and bool(b))))
    T.write("methods_agreement.tsv", rows)
    import collections
    print(len(rows), "papers; second reading states a release:", sum(bool(r["second"]) for r in rows),
          "; first:", sum(bool(r["first"]) for r in rows), "; agree:", sum(r["agree"] for r in rows),
          collections.Counter(r["annotation"].split(":")[0] for r in second))


def main(argv=None):
    what = (argv or sys.argv[1:] or ["export"])[0]
    export() if what == "export" else agree()


if __name__ == "__main__":
    sys.exit(main())
