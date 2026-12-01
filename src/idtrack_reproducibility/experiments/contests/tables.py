"""The tables of the contests experiment beside the outcome files (docs/experiments/contests.md, "The tables"), each
from the reference's rows and the truths' open rows; written by the step `contests` under `<label>/tables/`:

- `right_copy_paired.tsv`: every retired id whose record names several genes, per organism, relation and truth: the
  nearest place's one gene, Ensembl's unique top score's one gene and the record's set (by the one scoring rule),
  against the truth's gene, paired;
- `first_exception_detector.tsv`: every id listed at the release read and at the target, one unit per gene, per
  organism, relation and truth: whose molecules (or fingerprint) stayed on the id and whose moved, by what the
  statements say (flagged: the record names the id and content one other gene; equal votes: content names the id and
  one other gene with equal votes; other dissent; not flagged), and whether the gene moved to is the one content
  names;
- `first_exception_authorities.tsv`: the ids of the two classes, both halves, by what the committee's own dated files
  pair the id's record with today (open half by the committee identifier) and what NCBI's own pairing pairs the id's
  NCBI gene of the release read with today: two printed columns that judge nothing;
- `record_one_successor.tsv`: every retired id whose record names one gene, per organism, relation and truth, by what
  the identical place and content say of that gene;
- `first_speaks.tsv`: every retired id at the first statement of the order that names a gene for it, both halves, with
  the share right on the open half per truth.
"""
import csv
import gzip
import os
from collections import Counter, defaultdict

from idtrack_reproducibility.experiments.contests import bar as BAR
from idtrack_reproducibility.experiments.contests import contest as CT
from idtrack_reproducibility.experiments.contests import matrix as MX
from idtrack_reproducibility.experiments.contests import truths as TR

NCBI_DATABASE = "EntrezGene"  # the name under which Ensembl files NCBI's gene ids (its cross-reference rows)


def _truth(tables, name, org, u):
    """The open truth of a unit, or None (no truth, sealed, or not one gene)."""
    t = tables.get((name, org))
    if t is None or u.key in t.sealed:
        return None
    x = t.get(u.key)
    return x if x is not None and x.kind == "one" else None


def _use(truth, statement, relation):
    cell = MX.allowed(truth, statement, relation if statement == "place" else None, None, MX.AGREEMENT)
    return "forbidden" if cell is None else cell


def right_copy_paired(reference, tables):
    rows = []
    for org, units in sorted(reference.items()):
        c = defaultdict(Counter)
        for u in units:
            if u["set"] != "retired" or len(u["record"]) < 2:
                continue
            for tname in ("committees", "sequence"):
                t = _truth(tables, tname, org, u)
                if t is None:
                    continue
                k = c[(u["relation"], tname)]
                k["judged"] += 1
                k["truth_in_record"] += int(t.gene in u["record"])
                k["record_set_expected_right"] += BAR.score(u["record"], t.gene)[0]
                p = CT.place_selects(u, u["record"])
                s = u["top"][1] if u["top"][0] == "top" else None
                if p:
                    k["place_one_gene"] += 1
                    k["place_exact"] += int(p == t.gene)
                if s:
                    k["score_one_gene"] += 1
                    k["score_exact"] += int(s == t.gene)
                k["place_exact_score_not"] += int(p == t.gene and s != t.gene)
                k["score_exact_place_not"] += int(s == t.gene and p != t.gene)
        for (rel, tname), k in sorted(c.items()):
            rows.append(dict(organism=org, relation=rel, truth=tname, place_use=_use(tname, "place", rel),
                             score_use=_use(tname, "record", rel), judged=k["judged"],
                             truth_in_record=k["truth_in_record"], place_one_gene=k["place_one_gene"],
                             place_exact=k["place_exact"], place_other=k["place_one_gene"] - k["place_exact"],
                             score_one_gene=k["score_one_gene"], score_exact=k["score_exact"],
                             score_other=k["score_one_gene"] - k["score_exact"],
                             record_set_expected_right=round(k["record_set_expected_right"], 2),
                             place_exact_score_not=k["place_exact_score_not"],
                             score_exact_place_not=k["score_exact_place_not"]))
    return rows


def flag_class(u):
    """What the statements say of an id listed at both releases."""
    g = u["gene_id"]
    if u["record"] != [g]:
        return "record_names_another"
    content = u["content"]
    if len(content) == 1 and content != [g]:
        return "flagged"
    if len(content) == 2 and g in content:
        return "equal_votes"
    if content and g not in content:
        return "other_dissent"
    return "not_flagged"


def first_exception_detector(reference, tables):
    rows = []
    for org, units in sorted(reference.items()):
        for tname in ("molecules", "expression"):
            t = tables.get((tname, org))
            if t is None or not t.rows:
                continue
            best = {}
            for u in units:
                if u["set"] != "listed" or not u["own_listed"]:
                    continue
                if u.key not in t.rows and u.key not in t.sealed:
                    continue
                k = (u["relation"], u["gene_id"])
                if k not in best or u["read"] < best[k]["read"]:
                    best[k] = u
            c = defaultdict(Counter)
            for (rel, g), u in best.items():
                x = _truth(tables, tname, org, u)
                k = c[(rel, flag_class(u))]
                if u.key in t.sealed:
                    k["sealed"] += 1
                    continue
                if x is None:
                    k["truth_not_one_gene"] += 1
                    continue
                k["judged"] += 1
                if x.gene == g:
                    k["stayed"] += 1
                else:
                    k["moved"] += 1
                    k["moved_to_the_gene_content_names"] += int(x.gene in u["content"] and x.gene != g)
            for (rel, cls), k in sorted(c.items()):
                rows.append(dict(organism=org, relation=rel, truth=tname, statements=cls, judged=k["judged"],
                                 stayed=k["stayed"], moved=k["moved"],
                                 moved_to_the_gene_content_names=k["moved_to_the_gene_content_names"],
                                 truth_not_one_gene=k["truth_not_one_gene"], sealed=k["sealed"]))
    return rows


def _xrefs(path, databases):
    """{database: ({gene id: accessions}, {accession: gene ids})} of one release's cross-reference rows."""
    out = {d: (defaultdict(set), defaultdict(set)) for d in databases}
    if not os.path.exists(path):
        return out
    with gzip.open(path, "rt", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            d = r["db_name"]
            if d in out:
                g = TR.stable(r["gene_id"])
                out[d][0][g].add(r["acc"])
                out[d][1][r["acc"]].add(g)
    return out


def _side(genes, g, h):
    if not genes:
        return "no Ensembl gene"
    return "both" if g in genes and h in genes else "the id itself" if g in genes else \
        "content's gene" if h in genes else "another gene"


def first_exception_authorities(reference, committees_folder, truth_store):
    rows = []
    for org, units in sorted(reference.items()):
        path = os.path.join(committees_folder, f"ensembl_ids_{org}.tsv.gz")
        dated = TR.committee_dated_living(path)
        pairs = defaultdict(set)
        g2e = os.path.join(truth_store, org, "ncbi", "gene2ensembl.tsv.gz")
        if os.path.exists(g2e):
            with gzip.open(g2e, "rt") as f:
                next(f)
                for line in f:
                    p = line.rstrip("\n").split("\t")
                    pairs[p[1]].add(p[2])
        snapshot = max((x["target"] for x in units if x["set"] == "retired"), default=None)
        first = {}
        for u in units:
            if u["set"] != "listed" or not u["own_listed"] or u["target"] != snapshot:
                continue
            cls = flag_class(u)
            if cls not in ("flagged", "equal_votes"):
                continue
            k = (u["relation"], cls, u["gene_id"])  # each class counts its genes at their earliest release in it
            if k not in first or u["read"] < first[k]["read"]:
                first[k] = u
        xrefs = {}
        c = Counter()
        for (rel, _cls, g), u in sorted(first.items()):
            others = [x for x in u["content"] if x != g]
            h = others[0] if others else ""
            if g in dated:
                committee = _side({dated[g]} - {""}, g, h)
            else:
                committee = "no dated reading (or sealed)"
            if u["read"] not in xrefs:
                xrefs[u["read"]] = _xrefs(os.path.join(truth_store, org, "core_xref", f"{u['read']}.tsv.gz"),
                                          (NCBI_DATABASE,))
            by_gene, by_acc = xrefs[u["read"]][NCBI_DATABASE]
            own = {a for a in by_gene.get(g, ()) if by_acc[a] == {g}}
            if not by_gene.get(g):
                ncbi = "no NCBI gene at the release read"
            elif not own:
                ncbi = "NCBI gene shared with another gene then"
            else:
                ncbi = _side(set().union(*(pairs.get(a, set()) for a in own)), g, h)
            c[(rel, flag_class(u), committee, ncbi)] += 1
        for (rel, cls, committee, ncbi), n in sorted(c.items()):
            rows.append(dict(organism=org, relation=rel, statements=cls, committee_dated_reading=committee,
                             ncbi_own_pairing=ncbi, genes=n))
    return rows


def _place_state(u, r):
    if u["place"]:
        return "the record's gene" if r in u["place"] else "another gene"
    return "no gene" if u["place_compared"] == "1" else "not comparable"


def _content_state(u, r):
    if not u["content"]:
        return "silent"
    if u["content"] == [r]:
        return "the record's gene"
    return "with others" if r in u["content"] else "another gene"


def record_one_successor(reference, tables):
    rows = []
    for org, units in sorted(reference.items()):
        c = defaultdict(Counter)
        for u in units:
            if u["set"] != "retired" or len(u["record"]) != 1:
                continue
            r = u["record"][0]
            ps, cs = _place_state(u, r), _content_state(u, r)
            c[(u["relation"], ps, cs, "")]["both_halves"] += 1
            for tname in ("sequence", "committees"):
                t = _truth(tables, tname, org, u)
                if t is None:
                    continue
                k = c[(u["relation"], ps, cs, tname)]
                k["judged"] += 1
                k["right"] += int(t.gene == r)
        for (rel, ps, cs, tname), k in sorted(c.items()):
            if not tname:
                continue
            n = k["judged"]
            lo, hi = BAR.wilson(k["right"], n)
            rows.append(dict(organism=org, relation=rel, place=ps, content=cs, truth=tname,
                             ids_both_halves=c[(rel, ps, cs, "")]["both_halves"], judged=n, record_right=k["right"],
                             share=round(k["right"] / n, 4) if n else "", low=round(lo, 4) if n else "",
                             high=round(hi, 4) if n else ""))
    return rows


def first_speaks(reference, tables):
    rows = []
    for org, units in sorted(reference.items()):
        c = defaultdict(Counter)
        for u in units:
            if u["set"] != "retired":
                continue
            if u["record"]:
                rung, genes = ("record_one_gene" if len(u["record"]) == 1 else "record_several"), u["record"]
            elif u["content"]:
                rung, genes = ("content_one_gene" if len(u["content"]) == 1 else "content_several"), u["content"]
            elif u["place"]:
                rung, genes = ("place_one_gene" if len(u["place"]) == 1 else "place_several"), u["place"]
            else:
                rung, genes = "none", []
            k = c[(u["relation"], rung)]
            k["ids_both_halves"] += 1
            statement = rung.split("_")[0]
            for tname in ("sequence", "committees"):
                t = _truth(tables, tname, org, u)
                if t is None or not genes:
                    continue
                use = _use(tname, statement, u["relation"])
                if use == "forbidden":
                    k[f"{tname}_forbidden"] += 1
                    continue
                k[f"{tname}_judged"] += 1
                k[f"{tname}_right"] += BAR.score(genes, t.gene)[0]
                k[f"{tname}_use_{use}"] = 1
        for (rel, rung), k in sorted(c.items()):
            row = dict(organism=org, relation=rel, first_speaks=rung, ids_both_halves=k["ids_both_halves"])
            for tname in ("sequence", "committees"):
                n = k[f"{tname}_judged"]
                row[f"{tname}_judged"] = n
                row[f"{tname}_right"] = round(k[f"{tname}_right"], 2)
                row[f"{tname}_use"] = ("agreement" if k.get(f"{tname}_use_agreement") else
                                       "accuracy" if n else ("forbidden" if k[f"{tname}_forbidden"] else ""))
            rows.append(row)
    return rows


NAMES = ("right_copy_paired", "first_exception_detector", "first_exception_authorities", "record_one_successor",
         "first_speaks")


def write_all(base, reference, tables, lineages, committees_folder, truth_store):
    out = os.path.join(base, "tables")
    CT.write_tsv(os.path.join(out, "right_copy_paired.tsv"), right_copy_paired(reference, tables))
    CT.write_tsv(os.path.join(out, "first_exception_detector.tsv"), first_exception_detector(reference, tables))
    CT.write_tsv(os.path.join(out, "first_exception_authorities.tsv"),
                 first_exception_authorities(reference, committees_folder, truth_store))
    CT.write_tsv(os.path.join(out, "record_one_successor.tsv"), record_one_successor(reference, tables))
    CT.write_tsv(os.path.join(out, "first_speaks.tsv"), first_speaks(reference, tables))
