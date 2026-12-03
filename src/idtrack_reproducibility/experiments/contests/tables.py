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


def _use(truth, statement, relation, how=None):
    cell = MX.allowed(truth, statement, relation if statement == "place" else None, how, MX.AGREEMENT)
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


def first_speaks(reference, tables, committee_db=None):
    """Every retired id at the first statement of the order that names a gene for it (record, content, place, keys),
    both halves, with its share right by sequence and the committees where the matrix allows (keys through the
    committee's own record, `committee_db`: {organism: database}, never by the committees)."""
    rows = []
    for org, units in sorted(reference.items()):
        committee = (committee_db or {}).get(org, "")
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
            elif u["keys"]:
                rung, genes = ("keys_one_gene" if len(u["keys"]) == 1 else "keys_several"), u["keys"]
            else:
                rung, genes = "none", []
            k = c[(u["relation"], rung)]
            k["ids_both_halves"] += 1
            statement = rung.split("_")[0]
            for tname in ("sequence", "committees"):
                t = _truth(tables, tname, org, u)
                if t is None or not genes:
                    continue
                how = None
                if statement == "keys":
                    how = "committee" if committee and any(committee in u.get("keys_by", {}).get(g, ())
                                                           for g in genes) else "other"
                use = _use(tname, statement, u["relation"], how)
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


def libraries_judged_before(path):
    """{organism: libraries} that a published truths table of an earlier run read (its `library_pairs_<library>`
    columns): the libraries of a measurement made before."""
    out = {}
    if path and os.path.exists(path):
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r["truth"] == "molecules":
                    out[r["organism"]] = {k[len("library_pairs_"):] for k, v in r.items()
                                          if k.startswith("library_pairs_") and v not in ("", "0")}
    return out


def holds_more_than_half(u, gene):
    """Whether `gene` holds more than half of the id's transcripts of the release read."""
    return u["votes"].get(gene, 0) * 2 > int(u["transcripts"] or 0)


WORDINGS = ("strictly_more_than_the_id", "more_than_half")


def fresh_class(units, table, old_genes, wording):
    """{(relation, gene id): (unit, holder)} of the first exception's class by one wording, among the genes not in
    `old_genes` that the molecules table holds (open or sealed), each gene at the earliest release read it holds."""
    best = {}
    for u in units:
        if u["set"] != "listed" or not u["own_listed"] or u["record"] != [u["gene_id"]]:
            continue
        if wording == WORDINGS[0]:
            holder = u["content"][0] if len(u["content"]) == 1 and u["content"] != [u["gene_id"]] else None
        else:
            hit = [g for g in u["votes"] if g != u["gene_id"] and holds_more_than_half(u, g)]
            holder = hit[0] if len(hit) == 1 else None
        if not holder or u["gene_id"] in old_genes:
            continue
        if u.key not in table.rows and u.key not in table.sealed:
            continue
        g = (u["relation"], u["gene_id"])
        if g not in best or u["read"] < best[g][0]["read"]:
            best[g] = (u, holder)
    return best


FRESH_ENOUGH = 35  # the judged fresh units of wording (i) within one assembly at which the continued test is judged
FRESH_MOST = 4  # the further libraries after which it is judged in any case


def fresh_continued(units, molecules, target, belongs, before, order, judge=False, lineages=None):
    """The first exception's fresh test continued over the libraries `order` (the first the library already judged,
    then the further ones in the order they are counted; only those whose truth exists). A gene is fresh where no
    library counted before it judges it (`before`: the first run's libraries); each fresh unit is judged by the
    molecules of the libraries counted up to the one that made it fresh. Returns (counts, cells, judged units):
    `counts`, per library in order, the fresh units and how many are judged, by wording and relation, with no verdict,
    and whether the test is judged there (`judged_here`: the first library after which the judged units of wording
    (i) within one assembly number at least `FRESH_ENOUGH`, or the `FRESH_MOST`-th further library); `cells` and the
    judged units only where `judge` is given and the test is judged at the last library of `order` (else empty)."""
    counted, pools, counts, stop = list(before), [], [], None
    keep = defaultdict(dict)  # wording -> {(relation, gene): (unit, holder, library)}
    tables = {}
    for i, lib in enumerate(order):
        old = TR.molecules(molecules, target, belongs, libraries_only=set(counted))
        old_genes = {k[0] for k in set(old.rows) | old.sealed}
        counted.append(lib)
        t = TR.molecules(molecules, target, belongs, libraries_only=set(counted))
        tables[lib] = t
        for wording in WORDINGS:
            for g, (u, holder) in fresh_class(units, t, old_genes, wording).items():
                keep[wording].setdefault(g, (u, holder, lib))
        row = dict(library=lib, position=i)
        for wording in WORDINGS:
            for rel in CT.RELATIONS:
                xs = [(u, lb) for (r_, _), (u, _h, lb) in keep[wording].items() if r_ == rel]
                n = sum(1 for u, lb in xs if u.key not in tables[lb].sealed and tables[lb].get(u.key) is not None
                        and tables[lb].get(u.key).kind == "one")
                row[f"{wording}_{rel}_units"] = len(xs)
                row[f"{wording}_{rel}_judged"] = n
        further = i  # the first library of `order` is the one already judged; the further ones follow it
        here = stop is None and (row[f"{WORDINGS[0]}_same_judged"] >= FRESH_ENOUGH or further >= FRESH_MOST)
        row["judged_here"] = int(here)
        if here:
            stop = lib
        counts.append(row)
    cells, judged = [], []
    if judge and stop is not None and stop == order[-1]:
        lineages = lineages or {}
        for wording in WORDINGS:
            for rel in CT.RELATIONS:
                c, clusters = Counter(), []
                for (r_, g), (u, holder, lib) in sorted(keep[wording].items()):
                    if r_ != rel:
                        continue
                    t = tables[lib]
                    c["units"] += 1
                    if u.key in t.sealed:
                        c["sealed"] += 1
                        continue
                    x = t.get(u.key)
                    if x is None or x.kind != "one":
                        c["truth_not_one_gene"] += 1
                        continue
                    c["judged"] += 1
                    right = x.gene == holder
                    c["holder_right"] += int(right)
                    c["id_right"] += int(x.gene == g)
                    clusters.append((lineages.get(g, g), right))
                    judged.append(dict(relation=rel, wording=wording, library=lib, gene_id=g, read=u["read"],
                                       target=u["target"], holder=holder, truth_gene=x.gene, truth_detail=x.detail,
                                       holder_right=int(right)))
                if not c["units"]:
                    continue
                n, r = c["judged"], c["holder_right"]
                lo, hi = BAR.wilson(r, n)
                blo, bhi = BAR.lineage_interval(clusters, seed=f"first_exception_fresh_continued:{wording}:{rel}")
                row = dict(relation=rel, wording=wording, judged_at=stop, units=c["units"], sealed=c["sealed"],
                           truth_not_one_gene=c["truth_not_one_gene"], judged=n, holder_right=r,
                           id_right=c["id_right"], share=round(r / n, 4) if n else "",
                           low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                           lineage_low=round(blo, 4) if n else "", lineage_high=round(bhi, 4) if n else "")
                for b in BAR.BARS:
                    row[f"outcome_{b:.2f}"] = BAR.outcome([(r, n)], bar=b)
                decisive = wording == WORDINGS[0] and rel == "same"
                row["word"] = ("holder" if row["outcome_0.90"] == "decides" else "tie") if decisive else ""
                row["note"] = ("the test: for a count matrix, whether the gene that holds the transcripts decides; a "
                               "single identifier keeps the tie" if decisive else "printed beside the test")
                cells.append(row)
    return counts, cells, judged


def first_exception_fresh(reference, tables, before, organisms, lineages=None):
    """The first exception on fresh genes, both wordings declared beforehand: (i) the record names the id itself and
    one other gene holds strictly more of its transcripts of the release read than the id does (content names that
    gene); (ii) the record names the id itself and one other gene holds more than half of them. Units: ids listed at
    the release read and at the target whose gene no library of the earlier measurement judged (`before`:
    {organism: {(gene id, read, target)} that those libraries held, open or sealed}), one per gene at the earliest
    release read at which a library judges it in the class; judged by the molecules of every library. Returns (cells,
    units): per wording, relation and organism the judged units, the holder right with Wilson's interval and the
    interval by lineage, and the bar's outcome; per wording and relation the outcome over the cells; every judged
    unit."""
    lineages = lineages or {}
    cells, units = [], []
    for org in organisms:
        t = tables.get(("molecules", org))
        if t is None:
            continue
        old_genes = {k[0] for k in before.get(org, set())}
        for wording in WORDINGS:
            best = fresh_class(reference.get(org, ()), t, old_genes, wording)
            for rel in CT.RELATIONS:
                c, clusters = Counter(), []
                for (r_, g), (u, holder) in sorted(best.items()):
                    if r_ != rel:
                        continue
                    c["units"] += 1
                    if u.key in t.sealed:
                        c["sealed"] += 1
                        continue
                    x = t.get(u.key)
                    if x is None or x.kind != "one":
                        c["truth_not_one_gene"] += 1
                        continue
                    c["judged"] += 1
                    right = x.gene == holder
                    c["holder_right"] += int(right)
                    c["id_right"] += int(x.gene == g)
                    clusters.append((lineages.get(org, {}).get(g, g), right))
                    units.append(dict(organism=org, relation=rel, wording=wording, gene_id=g, read=u["read"],
                                      target=u["target"], holder=holder, holder_transcripts=u["votes"].get(holder, 0),
                                      id_transcripts=u["votes"].get(g, 0), transcripts=u["transcripts"],
                                      truth_gene=x.gene, truth_detail=x.detail, holder_right=int(right)))
                if not c["units"]:
                    continue
                n, r = c["judged"], c["holder_right"]
                lo, hi = BAR.wilson(r, n)
                blo, bhi = BAR.lineage_interval(clusters, seed=f"first_exception_fresh:{wording}:{rel}:{org}")
                row = dict(organism=org, relation=rel, wording=wording, truth="molecules", units=c["units"],
                           sealed=c["sealed"], truth_not_one_gene=c["truth_not_one_gene"], judged=n, holder_right=r,
                           id_right=c["id_right"], neither=n - r - c["id_right"],
                           share=round(r / n, 4) if n else "", low=round(lo, 4) if n else "",
                           high=round(hi, 4) if n else "", lineage_low=round(blo, 4) if n else "",
                           lineage_high=round(bhi, 4) if n else "", lineages=len({x for x, _ in clusters}))
                for b in BAR.BARS:
                    row[f"cell_{b:.2f}"] = BAR.outcome([(r, n)], bar=b)
                cells.append(row)
    for rel in CT.RELATIONS:
        for wording in WORDINGS:
            cs = [(x["holder_right"], x["judged"]) for x in cells
                  if x["organism"] != "all" and x["wording"] == wording and x["relation"] == rel]
            out = {b: BAR.outcome(cs, bar=b) if cs else "not_run" for b in BAR.BARS}
            cells.append(dict(organism="all", relation=rel, wording=wording, truth="molecules",
                              judged=sum(n for _, n in cs), holder_right=sum(r for r, _ in cs),
                              cells_with_30=sum(1 for _, n in cs if n >= BAR.MIN_UNITS),
                              **{f"outcome_{b:.2f}": out[b] for b in BAR.BARS},
                              word="holder" if out[0.90] == "decides" else "tie",
                              note="for a count matrix only: whether the tie becomes the gene that holds the "
                                   "transcripts; a list of genes keeps the tie"))
    return cells, units


def _share_row(right, n, clusters, seed):
    lo, hi = BAR.wilson(right, n)
    blo, bhi = BAR.lineage_interval(clusters, seed=seed)
    return dict(share=round(right / n, 4) if n else "", low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                lineage_low=round(blo, 4) if n else "", lineage_high=round(bhi, 4) if n else "")


def place_where_record_ends_by_molecules(reference, retired_units, tables=None, lineages=None):
    """The identical place where the record ends, judged by molecules. Units: the recount's retired units of the open
    half (`retired_units`: {organism: rows of its units file}) that hold enough molecules to be judged and whose record
    ends (no recorded successor). The engine's rule speaks where record and content are silent at the release read and
    one gene of the target lies at the identical place through the chain; against the molecules' top gene of the
    library (the gene of the target that receives most of the unit's single-gene molecules). Beside it, for the same
    units, the recount's place (the old model's exons carried by the chain overlapping one gene of the target by exon
    bases on the strand, or dominated by one). Reach (the rule speaks) and rightness (its gene is the top gene) apart.
    Through a chain the molecules may judge place; within one assembly the matrix forbids it and only reach is
    printed. Beside the reach, where the units go instead: the record names a gene at the release read (the
    recount's record is read at the id's last release), content speaks first, or no one gene lies at the identical
    place. One line per library; then the distinct genes of every library (the libraries share genes, so their
    counts are not added), judged by the contests' molecules truth (one gene where every library that judges the gene
    agrees). Returns (rows, units)."""
    tables, lineages = tables or {}, lineages or {}
    rows, units = [], []
    for org, recs in sorted(retired_units.items()):
        ref = {u.key: u for u in reference.get(org, ()) if u["set"] == "listed"}
        lin = lineages.get(org, {})
        per, clusters, distinct = defaultdict(Counter), defaultdict(list), {}
        for r in recs:
            if r.get("fold") != "open" or r.get("judged") != "True" or r.get("record") != "none":
                continue
            key = (r["gene_id"], int(r["a"]), int(r["b"]))
            u = ref.get(key)
            rel = u["relation"] if u else "not_in_reference"
            c = per[(r["library"], rel)]
            c["units"] += 1
            if u is None:
                continue
            speaks = not u["record"] and not u["content"] and len(u["place"]) == 1
            c["record_speaks"] += int(bool(u["record"]))
            c["content_speaks_first"] += int(not u["record"] and bool(u["content"]))
            c["nothing_speaks_by_place"] += int(not u["record"] and not u["content"] and len(u["place"]) != 1)
            judge = MX.allowed("molecules", "place", rel) is not None
            top = TR.stable(r["top_gene"]) if r["top_gene"] else ""
            wide = [TR.stable(g) for g in r["place_gene"].split(";") if g]
            wide_one = wide[0] if len(wide) == 1 else ""
            c["recount_place_names"] += int(bool(wide_one))
            c["recount_place_top"] += int(bool(wide_one) and wide_one == top)
            if speaks:
                c["rule_speaks"] += 1
                c["rule_top"] += int(u["place"][0] == top)
                c["recount_place_names_where_rule_speaks"] += int(bool(wide_one))
                c["recount_place_top_where_rule_speaks"] += int(bool(wide_one) and wide_one == top)
                c["recount_place_same_gene_as_rule"] += int(wide_one == u["place"][0])
                clusters[(r["library"], rel)].append((lin.get(u["gene_id"], u["gene_id"]), u["place"][0] == top))
            distinct.setdefault((rel, u["gene_id"]), (u, speaks, wide_one))
            units.append(dict(organism=org, library=r["library"], gene_id=u["gene_id"], read=key[1], target=key[2],
                              relation=rel, molecules=r["molecules"], rule_speaks=int(speaks),
                              rule_gene=u["place"][0] if speaks else "", top_gene=top, recount_place_gene=wide_one,
                              judged_by_matrix=int(judge)))
        for (lib, rel), c in sorted(per.items()):
            judge = rel in CT.RELATIONS and MX.allowed("molecules", "place", rel) is not None
            row = dict(organism=org, library=lib, relation=rel, units=c["units"], record_speaks=c["record_speaks"],
                       content_speaks_first=c["content_speaks_first"],
                       nothing_speaks_by_place=c["nothing_speaks_by_place"], rule_speaks=c["rule_speaks"],
                       rule_top=c["rule_top"] if judge else "")
            row.update(_share_row(c["rule_top"], c["rule_speaks"], clusters[(lib, rel)],
                                  f"place_where_record_ends:{org}:{lib}:{rel}") if judge else {})
            row.update({k: c[k] for k in ("recount_place_names", "recount_place_top",
                                          "recount_place_names_where_rule_speaks",
                                          "recount_place_top_where_rule_speaks", "recount_place_same_gene_as_rule")})
            row["note"] = ("judged: place through a chain" if judge else
                           "within one assembly the molecules may not judge place: reach only")
            rows.append(row)
        t = tables.get(("molecules", org))
        for rel in sorted({k[0] for k in distinct}):
            c, cl = Counter(), []
            judge = rel in CT.RELATIONS and MX.allowed("molecules", "place", rel) is not None
            for (r_, g), (u, speaks, wide_one) in sorted(distinct.items()):
                if r_ != rel:
                    continue
                c["units"] += 1
                c["rule_speaks"] += int(speaks)
                c["recount_place_names"] += int(bool(wide_one))
                x = None if t is None or u.key in t.sealed else t.get(u.key)
                if x is None or x.kind != "one":
                    c["truth_not_one_gene"] += 1
                    continue
                c["judged"] += 1
                c["recount_place_right"] += int(wide_one == x.gene)
                if speaks:
                    c["rule_judged"] += 1
                    c["rule_right"] += int(u["place"][0] == x.gene)
                    cl.append((lin.get(g, g), u["place"][0] == x.gene))
            row = dict(organism=org, library="distinct genes of every library (the contests' molecules truth)",
                       relation=rel, units=c["units"], rule_speaks=c["rule_speaks"],
                       truth_not_one_gene=c["truth_not_one_gene"], judged=c["judged"],
                       rule_judged=c["rule_judged"], rule_right=c["rule_right"] if judge else "")
            row.update(_share_row(c["rule_right"], c["rule_judged"], cl, f"place_where_record_ends:{org}:all:{rel}")
                       if judge else {})
            row.update(recount_place_names=c["recount_place_names"], recount_place_right=c["recount_place_right"],
                       note="judged: place through a chain" if judge else
                       "within one assembly the molecules may not judge place: reach only")
            rows.append(row)
    return rows, units


def scheme_rules(readings, units_path, genes=None):
    """The scheme rules judged by the paper's own lead variants (the association experiment's truth of place, its
    `score.place`): per relation and reading (the scheme's database and the database it embeds), the units read, those
    whose reading names one gene, several, or none, and of those naming one gene the shares whose gene holds a lead
    variant (`on`), is on or nearest to one (`nearest`) or lies within 1 Mb of one (`within_1mb`), each with Wilson's
    interval and a bootstrap over papers, and the bar's outcome at each. The units are the association experiment's
    that it does not hold out (`readings` holds no other). Returns (rows, units)."""
    from idtrack_reproducibility.experiments.uc_gwas import score as GS

    MX.judge("lead_variant", "keys", how="other")
    MX.judge("lead_variant", "keys", how="committee")
    genes = genes or GS.Genes()
    pos = {}
    with gzip.open(units_path, "rt", newline="") as f:
        for u in csv.DictReader(f, delimiter="\t"):
            if u["held_out"] == "0":
                pos[(u["pmid"], u["string"])] = GS.positions(u["positions"])
    strengths = (("on", ("on",)), ("nearest", ("on", "nearest")), ("within_1mb", ("on", "nearest", "near")))
    per, units = defaultdict(list), []
    for r in readings:
        p = pos.get((r["pmid"], r["string"]))
        if p is None:
            continue
        answer = [g for g in r["genes"].split(";") if g]
        outcome, _ = GS.place(answer, p, genes)
        x = dict(r, outcome=outcome)
        units.append(x)
        for cls in (f"{r['scheme']}:{r['database']}", "every reading"):
            per[(r["relation"], cls)].append(x)
    rows = []
    for (rel, cls), xs in sorted(per.items()):
        one = [x for x in xs if x["outcome"] not in ("none", "tie", "no_place")]
        row = dict(relation=rel, cls=cls, truth="lead_variant", units=len(xs), papers=len({x["pmid"] for x in xs}),
                   names_one_gene=len(one) + sum(1 for x in xs if x["outcome"] == "no_place"),
                   names_several=sum(1 for x in xs if x["outcome"] == "tie"),
                   names_none=sum(1 for x in xs if x["outcome"] == "none"),
                   no_place=sum(1 for x in xs if x["outcome"] == "no_place"), judged=len(one))
        for name, ok in strengths:
            right = sum(1 for x in one if x["outcome"] in ok)
            lo, hi = BAR.wilson(right, len(one))
            blo, bhi = BAR.lineage_interval([(x["pmid"], x["outcome"] in ok) for x in one],
                                            seed=f"scheme_rules:{rel}:{cls}:{name}")
            row.update({f"right_{name}": right, f"share_{name}": round(right / len(one), 4) if one else "",
                        f"low_{name}": round(lo, 4) if one else "", f"high_{name}": round(hi, 4) if one else "",
                        f"paper_low_{name}": round(blo, 4) if one else "",
                        f"paper_high_{name}": round(bhi, 4) if one else ""})
            for b in BAR.BARS:
                row[f"cell_{name}_{b:.2f}"] = BAR.outcome([(right, len(one))], bar=b)
        row.update(word="read", note="the scheme rules are read; their share is printed at each strength of the "
                                     "truth of place (a reported gene is the authors' choice at the locus, not "
                                     "always the nearest)")
        rows.append(row)
    return rows, units


def keys_by_database(reference, tables, committee_db=None, separator_units=()):
    """Each database's rightness as a key, where a truth may judge it (open half), per organism, relation, truth and
    database: (1) keys speaking first (record, content and the identical place silent, keys naming one gene), over the
    units whose gene that database's record names (`alone`: the units it alone names it for), rows with at least
    `bar.MIN_UNITS` judged units; (2) keys as a separator of recorded successors, the units the contest judged
    (`separator_units`, its units file's rows), every database. The committees never judge a unit whose gene the
    committee's own record names (the matrix)."""
    c = defaultdict(Counter)
    for org, units in sorted(reference.items()):
        committee = (committee_db or {}).get(org, "")
        for u in units:
            if u["set"] != "retired" or u["record"] or u["content"] or u["place"] or len(u["keys"]) != 1:
                continue
            g = u["keys"][0]
            dbs = set(u.get("keys_by", {}).get(g, ()))
            for tname in ("sequence", "committees"):
                if tname == "committees" and committee in dbs:
                    continue
                t = _truth(tables, tname, org, u)
                if t is None:
                    continue
                for d in dbs:
                    k = c[("keys_first", org, u["relation"], tname, d)]
                    k["judged"] += 1
                    k["right"] += int(t.gene == g)
                    if len(dbs) == 1:
                        k["alone_judged"] += 1
                        k["alone_right"] += int(t.gene == g)
    by = {(o, u["gene_id"], u["read"], u["target"]): u for o, us in reference.items() for u in us}
    for r in separator_units:
        if r["truth"] not in ("sequence", "committees", "molecules"):
            continue
        u = by.get((r["organism"], r["gene_id"], int(r["read"]), int(r["target"])))
        if u is None:
            continue
        dbs = set(u.get("keys_by", {}).get(r["side"], ()))
        for d in dbs:
            k = c[("keys_as_separator", r["organism"], r["relation"], r["truth"], d)]
            k["judged"] += 1
            k["right"] += int(r["side"] == r["truth_gene"])
            if len(dbs) == 1:
                k["alone_judged"] += 1
                k["alone_right"] += int(r["side"] == r["truth_gene"])
    rows = []
    for (what, org, rel, tname, d), k in sorted(c.items()):
        n = k["judged"]
        if what == "keys_first" and n < BAR.MIN_UNITS:
            continue
        lo, hi = BAR.wilson(k["right"], n)
        rows.append(dict(statement=what, organism=org, relation=rel, truth=tname, database=d, judged=n,
                         right=k["right"], share=round(k["right"] / n, 4) if n else "",
                         low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                         alone_judged=k["alone_judged"], alone_right=k["alone_right"]))
    return rows


def key_continuity(base, organisms):
    """The rows of the step `key_continuity` of every organism that has them, as one table."""
    rows = []
    for o in organisms:
        path = os.path.join(base, "keys", f"{o}.tsv")
        if os.path.exists(path):
            with open(path, newline="") as f:
                rows += list(csv.DictReader(f, delimiter="\t"))
    return rows


NAMES = ("right_copy_paired", "first_exception_detector", "first_exception_authorities", "record_one_successor",
         "first_speaks")


def write_all(base, reference, tables, lineages, committees_folder, truth_store, committee_db=None):
    out = os.path.join(base, "tables")
    CT.write_tsv(os.path.join(out, "right_copy_paired.tsv"), right_copy_paired(reference, tables))
    CT.write_tsv(os.path.join(out, "first_exception_detector.tsv"), first_exception_detector(reference, tables))
    CT.write_tsv(os.path.join(out, "first_exception_authorities.tsv"),
                 first_exception_authorities(reference, committees_folder, truth_store))
    CT.write_tsv(os.path.join(out, "record_one_successor.tsv"), record_one_successor(reference, tables))
    CT.write_tsv(os.path.join(out, "first_speaks.tsv"), first_speaks(reference, tables, committee_db))
