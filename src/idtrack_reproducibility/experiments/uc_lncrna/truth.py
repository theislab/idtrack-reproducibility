"""The questions and their truths: every name of a paper of both halves, with what the paper itself says of it.

Usage: python -m idtrack_reproducibility.experiments.uc_lncrna.truth

Reads `tables/papers.tsv`, `abstract_names.tsv`, `text_names.tsv`, `primer_genes.tsv`, `printed_ids.tsv` and
`statements.tsv`, each read from the open half's texts, with the sealed half's beside them (`<name>_sealed.tsv`:
`fulltext --half sealed`, `primers --half sealed`), and writes:

- `tables/questions.tsv`: one row per (paper, name) of both halves: `unit`, `name`, `kind`, `in_abstract`, `fold`,
  `published`, `era_release` (`names.era_release`), `stated_release` (the release the paper's methods state, by the
  first reading; `STATED`), `stated_how`, and the two truths:
  - `primer_genes` (the genes of the target release the paper's own primers for this name measure, `|`-joined;
    `primers.py`), `primer_class` (`pair`, `one_primer`, `none`, or empty when the paper prints no primer for the
    name), `primer_pairs` (how many pairs), `primer_agree` (1 when every pair measures the same genes). A pair is not
    taken as the name's truth when its sequences stand in the same paper under another label too, or when the gene it
    measures is named, by its name at the target, as the label of another primer pair of the paper (a pair read under
    the wrong label: `claimed_twice`); nor when the transcripts hold it only in the other order (`pair_swapped`);
  - `printed_id` (the Ensembl gene id the paper prints beside the name), `printed_genes` (that id at the target: itself
    where it lives, else where Ensembl's record walks it, `names.Walk`), `printed_tier` (`alive`, `gene`, `product`,
    `none`).
- `tables/controls.tsv`: the instrument's check: every primer pair whose label is a current HGNC symbol of one
  Ensembl gene (reference genes, protein-coding genes), with whether the pair measures that gene.
- `tables/statements_by_paper.tsv`: the first reading of the annotation each paper used.

**Stated release** (the first reading, fixed before reading any answer): the GENCODE releases a paper's methods name
(`GENCODE 22`, `GENCODE v19`), as Ensembl releases (`names.GENCODE_TO_ENSEMBL`), and the Ensembl releases they name
(`Ensembl release 75`); one distinct release is the stated release (`stated_how` = `gencode` or `ensembl`); several
are `several` (no stated release); none is `none`.
"""
import collections
import csv
import os
import sys

from idtrack_reproducibility.experiments import fold as F
from idtrack_reproducibility.experiments.uc_lncrna import names as N
from idtrack_reproducibility.experiments.uc_lncrna import paths as P


def read(name):
    return read_tsv_path(P.tables(name))


def read_halves(name):
    """The rows of a table read from the open half's texts (`<name>.tsv`) and of its sealed half's (`<name>_sealed.tsv`,
    where that pass has run)."""
    sealed = P.tables(name[: -len(".tsv")] + "_sealed.tsv")
    return read(name) + (read_tsv_path(sealed) if os.path.exists(sealed) else [])


def read_tsv_path(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write(name, rows, cols=None):
    write_to(P.tables(name), rows, cols)


def write_to(path, rows, cols=None):
    with open(P.ensure(path), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols or list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def stated(rows):
    """{unit: (release or None, how)} from the statements (module docstring)."""
    by = collections.defaultdict(set)
    for r in rows:
        if r["kind"] == "gencode":
            v = int(r["value"])
            if v in N.GENCODE_TO_ENSEMBL:
                by[r["unit"]].add(("gencode", N.GENCODE_TO_ENSEMBL[v]))
        elif r["kind"] == "ensembl":
            v = int(r["value"])
            if 54 <= v <= P.SNAPSHOT:
                by[r["unit"]].add(("ensembl", v))
    out = {}
    for u, s in by.items():
        rels = {x for _, x in s}
        out[u] = (next(iter(rels)), "|".join(sorted({h for h, _ in s}))) if len(rels) == 1 else (None, "several")
    return out


def hgnc_one_gene():
    """{approved symbol: its one Ensembl gene id} of HGNC's current set."""
    out = {}
    with open(P.truth(*P.HGNC_CURRENT)) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["ensembl_gene_id"]:
                out[r["symbol"]] = r["ensembl_gene_id"]
    return out


def main(argv=None):
    papers = {r["unit"]: r for r in read("papers.tsv")}
    qs = {}
    for r in read("abstract_names.tsv"):
        if r["unit"] in papers:
            qs[(r["unit"], r["name"])] = dict(kind=r["kind"], in_abstract=1)
    for r in read_halves("text_names.tsv"):
        if r["unit"] in papers:
            qs.setdefault((r["unit"], r["name"]), dict(kind=r["kind"], in_abstract=0))
    st = stated(read_halves("statements.tsv"))
    dates = N.release_dates()
    pg = collections.defaultdict(list)
    allp = read_halves("primer_genes.tsv")
    name_at_target = {}
    import gzip
    with gzip.open(P.gene_table(P.SNAPSHOT), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            name_at_target[r["gene_id"]] = r["gene_name"]
    labels_of_seq = collections.defaultdict(set)
    labels_of_paper = collections.defaultdict(set)
    for r in allp:
        labels_of_paper[r["unit"]].add(r["label"].upper())
        for sq in (r["forward"], r["reverse"]):
            labels_of_seq[(r["unit"], sq)].add(r["label"])
    for r in allp:
        if r["label_kind"] not in ("clone", "accession"):
            continue
        shared = any(len(labels_of_seq[(r["unit"], sq)]) > 1 for sq in (r["forward"], r["reverse"]))
        other = {name_at_target.get(g, "").upper() for g in r["genes"].split("|") if g} - {""}
        if shared or (other & (labels_of_paper[r["unit"]] - {r["label"].upper()})):
            r = dict(r, cls="claimed_twice")
        pg[(r["unit"], r["label"])].append(r)
    ids = collections.defaultdict(set)
    for r in read_halves("printed_ids.tsv"):
        ids[(r["unit"], r["name"])].add(r["gene_id"])
    genes_at_target = {}
    with gzip.open(P.gene_table(P.SNAPSHOT), "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            genes_at_target[r["gene_id"]] = r
    walk = N.Walk()
    present = walk.tr.present
    rows = []
    for (u, n), q in sorted(qs.items()):
        p = papers[u]
        rel, how = st.get(u, (None, "none"))
        row = dict(unit=u, name=n, kind=q["kind"], in_abstract=q["in_abstract"], fold=F.fold_or_none(u),
                   published=p["first_published"], year=p["year"],
                   era_release=N.era_release(p["first_published"], dates) or "", stated_release=rel or "",
                   stated_how=how, primer_genes="", primer_class="", primer_pairs=0, primer_agree="",
                   printed_id="", printed_genes="", printed_tier="")
        pp = pg.get((u, n), [])
        if pp:
            pairs = [x for x in pp if x["cls"] == "pair"]
            if pairs:
                sets = {x["genes"] for x in pairs}
                genes = set().union(*(s.split("|") for s in sets)) - {""}
                row.update(primer_class="pair", primer_genes="|".join(sorted(genes)), primer_pairs=len(pairs),
                           primer_agree=int(len(sets) == 1))
            else:
                ones = [x for x in pp if x["cls"] == "one_primer"]
                row.update(primer_class="one_primer" if ones else "none", primer_pairs=len(pp),
                           primer_genes="|".join(sorted(set().union(*(x["genes"].split("|") for x in ones)) - {""}))
                           if ones else "")
        got = ids.get((u, n), set())
        if len(got) == 1:
            gid = next(iter(got))
            if gid in genes_at_target:
                row.update(printed_id=gid, printed_genes=gid, printed_tier="alive")
            else:
                seen = sorted(present.get(gid, ()))
                if seen:
                    genes, tier = walk.walk(gid, seen[-1], P.SNAPSHOT)
                    row.update(printed_id=gid, printed_genes="|".join(sorted(genes)), printed_tier=tier)
                else:
                    row.update(printed_id=gid, printed_tier="never_listed")
        elif len(got) > 1:
            row.update(printed_id="|".join(sorted(got)), printed_tier="several_ids")
        rows.append(row)
    write("questions.tsv", rows)
    hg = hgnc_one_gene()
    ctl = []
    for r in allp:
        if r["label_kind"] == "other" and r["label"] in hg:
            g = hg[r["label"]]
            ctl.append(dict(unit=r["unit"], label=r["label"], gene=g, cls=r["cls"], genes=r["genes"],
                            measures_it=int(g in r["genes"].split("|")),
                            only_it=int(r["genes"] == g)))
    write("controls.tsv", ctl, ["unit", "label", "gene", "cls", "genes", "measures_it", "only_it"])
    sb = [dict(unit=u, stated_release=v[0] or "", stated_how=v[1]) for u, v in sorted(st.items())]
    write("statements_by_paper.tsv", sb, ["unit", "stated_release", "stated_how"])
    c = collections.Counter((r["kind"], r["primer_class"] or "-", r["printed_tier"] or "-") for r in rows)
    print(len(rows), "questions;", dict(c))
    print("controls", len(ctl), "measure their gene", sum(x["measures_it"] for x in ctl),
          "pairs", sum(x["cls"] == "pair" for x in ctl))
    print("stated", collections.Counter(v[1] for v in st.values()))


if __name__ == "__main__":
    sys.exit(main())
