"""The tables of the contests experiment beside the outcome files (docs/experiments/contests.md, "The tables"), each
from the reference's rows and the truths' rows, judged on the open half, the sealed half and both of each truth (a
column `half`; `contest.halves`: the truth's own unit and its experiment's list of what was seen, with `judged_units`
and `left_out_seen`); written by the step `contests` under `<label>/tables/`, the open half in the published file and
the sealed half and both in its twin `<name>_sealed.tsv` (`contest.write_twins`):

- `right_copy_paired.tsv`: every retired id whose record names several genes, per organism, relation and truth: the
  nearest place's one gene, Ensembl's unique top score's one gene and the record's set (by the one scoring rule),
  against the truth's gene, paired;
- `first_exception_detector.tsv`: every id listed at the release read and at the target, one unit per gene, per
  organism, relation and truth: whose molecules (or fingerprint) stayed on the id and whose moved, by what the
  statements say (flagged: the record names the id and content one other gene; equal votes: content names the id and
  one other gene with equal votes; other dissent; not flagged), and whether the gene moved to is the one content
  names;
- `first_exception_authorities.tsv`: the ids of the two classes by what the committee's own dated files pair the id's
  record with today (per half of the committee identifier; the ids with no dated reading per half of the gene id, the
  molecules' unit) and what NCBI's own pairing pairs the id's NCBI gene of the release read with today: two printed
  columns that judge nothing;
- `record_one_successor.tsv`: every retired id whose record names one gene, per organism, relation and truth, by what
  the identical place and content say of that gene;
- `first_speaks.tsv`: the retired ids at the first statement of the order that names a gene for them, with the share
  right per truth on each half of that truth.

No unit of the sealed half shapes a published file: a table whose cells are fixed in advance prints every one of them
(`right_copy_paired`, `first_exception_detector`, `first_speaks`, the first exception on fresh genes); a table whose
cells are read from the units has a row of the open half only where units of the open half show the cell. The ids of
both halves per cell are the counts' (`counts.py`), published as the instrument's measure.
"""
import csv
import gzip
import os
from collections import Counter, defaultdict

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.contests import bar as BAR
from idtrack_reproducibility.experiments.contests import contest as CT
from idtrack_reproducibility.experiments.contests import matrix as MX
from idtrack_reproducibility.experiments.contests import truths as TR

NCBI_DATABASE = "EntrezGene"  # the name under which Ensembl files NCBI's gene ids (its cross-reference rows)


def _truth(tables, name, org, u):
    """The truth of a unit where it names one gene (of either half), or None."""
    t = tables.get((name, org))
    if t is None:
        return None
    x = t.get(u.key)
    return x if x is not None and x.kind == "one" else None


def _halves(tables, name, org, judged):
    """[(half, its judged (unit, truth) pairs, units left out as seen)] of pairs whose truth names one gene, by the
    truth's own unit (`contest.halves`)."""
    t = tables.get((name, org))
    return [(h, part, left) for h, part, left, _ in CT.halves(judged, t, key=lambda x: x[0].key)[0]]


def _units(pairs):
    return FO.judged_units(pairs, lambda x: x[1].unit)


def _use(truth, statement, relation, how=None):
    cell = MX.allowed(truth, statement, relation if statement == "place" else None, how, MX.AGREEMENT)
    return "forbidden" if cell is None else cell


def right_copy_paired(reference, tables):
    rows = []
    for org, units in sorted(reference.items()):
        cells = defaultdict(list)
        for u in units:
            if u["set"] != "retired" or len(u["record"]) < 2:
                continue
            for tname in ("committees", "sequence"):
                t = _truth(tables, tname, org, u)
                if t is not None:
                    cells[(u["relation"], tname)].append((u, t))
        grid = [(rel, tname) for rel in sorted(CT.RELATIONS) for tname in ("committees", "sequence")
                if tables.get((tname, org)) is not None]  # every relation and truth, whatever units there are
        for rel, tname in grid:
            pairs = cells[(rel, tname)]
            for half, part, left in _halves(tables, tname, org, pairs):
                k = Counter()
                for u, t in part:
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
                rows.append(dict(organism=org, relation=rel, truth=tname, half=half,
                                 place_use=_use(tname, "place", rel), score_use=_use(tname, "record", rel), judged=k["judged"],
                                 judged_units=_units(part), left_out_seen=left,
                                 truth_in_record=k["truth_in_record"], place_one_gene=k["place_one_gene"],
                                 place_exact=k["place_exact"], place_other=k["place_one_gene"] - k["place_exact"],
                                 score_one_gene=k["score_one_gene"], score_exact=k["score_exact"],
                                 score_other=k["score_one_gene"] - k["score_exact"],
                                 record_set_expected_right=round(k["record_set_expected_right"], 2),
                                 place_exact_score_not=k["place_exact_score_not"],
                                 score_exact_place_not=k["score_exact_place_not"]))
    return rows


FLAG_CLASSES = ("record_names_another", "flagged", "equal_votes", "other_dissent", "not_flagged")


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
            if t is None or not (t.rows or t.sealed):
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
            groups = defaultdict(list)
            for (rel, g), u in best.items():
                groups[(rel, flag_class(u))].append(u)
            for rel, cls in sorted((r, c) for r in CT.RELATIONS for c in FLAG_CLASSES):  # whatever units there are
                us = groups[(rel, cls)]
                for half, part, left, _ in CT.halves(us, t, key=lambda u: u.key)[0]:
                    k, judged = Counter(), []
                    for u in part:
                        x = _truth(tables, tname, org, u)
                        if x is None:
                            k["truth_not_one_gene"] += 1
                            continue
                        k["judged"] += 1
                        judged.append((u, x))
                        if x.gene == u["gene_id"]:
                            k["stayed"] += 1
                        else:
                            k["moved"] += 1
                            k["moved_to_the_gene_content_names"] += int(x.gene in u["content"])
                    rows.append(dict(organism=org, relation=rel, truth=tname, statements=cls, half=half,
                                     judged=k["judged"], judged_units=_units(judged), left_out_seen=left,
                                     stayed=k["stayed"], moved=k["moved"],
                                     moved_to_the_gene_content_names=k["moved_to_the_gene_content_names"],
                                     truth_not_one_gene=k["truth_not_one_gene"]))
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
        read = []  # (unit's committee identifier, its half, the row's key)
        for (rel, _cls, g), u in sorted(first.items()):
            others = [x for x in u["content"] if x != g]
            h = others[0] if others else ""
            if g in dated:
                gene, unit, half = dated[g]
                committee = _side({gene} - {""}, g, h)
            else:  # no committee unit: the gene id is the unit, the molecules' (`truths.BY`)
                unit, half, committee = g, FO.fold(g), "no dated reading"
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
            read.append((unit, half, (rel, flag_class(u), committee, ncbi)))
        cells = defaultdict(list)
        for x in read:
            cells[x[2]].append(x)
        for (rel, cls, committee, ncbi), xs in sorted(cells.items()):
            key = dict(organism=org, relation=rel, statements=cls, committee_dated_reading=committee,
                       ncbi_own_pairing=ncbi)
            dated_unit = committee != "no dated reading"
            for half, part, left in FO.halves(xs, "authority_record" if dated_unit else TR.EXPERIMENTS["molecules"],
                                              lambda x: x[0], lambda x: x[1]):
                if half == "open" and not part:  # a row of the open half only where its genes show the cell
                    continue
                rows.append(dict(key, half=half, genes=len(part), judged_units=FO.judged_units(part, lambda x: x[0]),
                                 left_out_seen=left))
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
    """Every retired id whose record names one gene, per organism, relation, what the identical place and content say
    of that gene, and truth, on each half of the truth; a row of the open half only where ids of the open half show
    the cell (the ids of both halves per cell are the counts', `counts.py`)."""
    rows = []
    for org, units in sorted(reference.items()):
        cells = defaultdict(list)
        for u in units:
            if u["set"] != "retired" or len(u["record"]) != 1:
                continue
            r = u["record"][0]
            ps, cs = _place_state(u, r), _content_state(u, r)
            for tname in ("sequence", "committees"):
                t = _truth(tables, tname, org, u)
                if t is not None:
                    cells[(u["relation"], ps, cs, tname)].append((u, t))
        for (rel, ps, cs, tname), pairs in sorted(cells.items()):
            for half, part, left in _halves(tables, tname, org, pairs):
                if half == "open" and not part:
                    continue
                n, right = len(part), sum(int(t.gene == u["record"][0]) for u, t in part)
                lo, hi = BAR.wilson(right, n)
                rows.append(dict(organism=org, relation=rel, place=ps, content=cs, truth=tname, half=half,
                                 judged=n, judged_units=_units(part), left_out_seen=left, record_right=right,
                                 share=round(right / n, 4) if n else "", low=round(lo, 4) if n else "",
                                 high=round(hi, 4) if n else ""))
    return rows


RUNGS = tuple(f"{k}_{n}" for k in ("record", "content", "place", "keys") for n in ("one_gene", "several"))
"""The first statement of the order that names a gene for an id, and whether it names one gene or several."""


def first_rung(u):
    """(rung, the genes it names) of a unit: the first statement of the order (record, content, place, keys) that
    names a gene; ("none", []) where none does."""
    for k in ("record", "content", "place", "keys"):
        if u[k]:
            return f"{k}_{'one_gene' if len(u[k]) == 1 else 'several'}", u[k]
    return "none", []


def first_speaks(reference, tables, committee_db=None):
    """Every retired id at the first statement of the order that names a gene for it (record, content, place, keys),
    with its share right by sequence and the committees where the matrix allows (keys through the committee's own
    record, `committee_db`: {organism: database}, never by the committees), on each half of each truth: a row per
    relation, statement (`RUNGS`, whatever ids there are) and half, each truth's columns of that half of its own units.
    The ids of both halves per statement are the counts' (`counts.py`)."""
    rows = []
    for org, units in sorted(reference.items()):
        committee = (committee_db or {}).get(org, "")
        cells = defaultdict(list)
        for u in units:
            if u["set"] != "retired":
                continue
            rung, genes = first_rung(u)
            for tname in ("sequence", "committees"):
                t = _truth(tables, tname, org, u)
                if t is not None and genes:
                    cells[(u["relation"], rung, tname)].append((u, t, genes))
        k = defaultdict(Counter)
        for (rel, rung, tname), xs in cells.items():
            statement = rung.split("_")[0]
            for half, part, left in _halves(tables, tname, org, xs):
                c = k[(rel, rung, half)]
                c[f"{tname}_left_out_seen"] += left
                judged = []
                for u, t, genes in part:
                    how = None
                    if statement == "keys":
                        how = "committee" if committee and any(committee in u.get("keys_by", {}).get(g, ())
                                                               for g in genes) else "other"
                    use = _use(tname, statement, u["relation"], how)
                    if use == "forbidden":
                        c[f"{tname}_forbidden"] += 1
                        continue
                    judged.append((u, t))
                    c[f"{tname}_judged"] += 1
                    c[f"{tname}_right"] += BAR.score(genes, t.gene)[0]
                    c[f"{tname}_use_{use}"] = 1
                c[f"{tname}_judged_units"] += _units(judged)
        for rel, rung in sorted((r, g) for r in CT.RELATIONS for g in RUNGS):
            for half in FO.HALVES:
                c = k[(rel, rung, half)]
                row = dict(organism=org, relation=rel, first_speaks=rung, half=half)
                for tname in ("sequence", "committees"):
                    n = c[f"{tname}_judged"]
                    row[f"{tname}_judged"] = n
                    row[f"{tname}_judged_units"] = c[f"{tname}_judged_units"]
                    row[f"{tname}_left_out_seen"] = c[f"{tname}_left_out_seen"]
                    row[f"{tname}_right"] = round(c[f"{tname}_right"], 2)
                    row[f"{tname}_use"] = ("agreement" if c.get(f"{tname}_use_agreement") else
                                           "accuracy" if n else ("forbidden" if c[f"{tname}_forbidden"] else ""))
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


def fresh_continued(units, molecules, target, belongs, before, order, judge=False, lineages=None, organism=None):
    """The first exception's fresh test continued over the libraries `order` (the first the library already judged,
    then the further ones in the order they are counted; only those whose truth exists). A gene is fresh where no
    library counted before it judges it (`before`: the first run's libraries); each fresh unit is judged by the
    molecules of the libraries counted up to the one that made it fresh. Returns (counts, cells, judged units).

    `counts`, per library in order: the fresh units of the open half and how many of them are judged, by wording and
    relation, with no verdict, and whether the test is judged there (`judged_here`: the first library after which the
    judged units of wording (i) within one assembly number at least `FRESH_ENOUGH`, or the `FRESH_MOST`-th further
    library). The units of every half held out (`fold.held_out` of the molecules' own unit under `organism`) are in
    no count, so no held-out unit decides where the test is judged; no library is counted after that one.

    With `judge`: `cells`, per wording, relation and half (`fold.halves` on the molecules' unit, the units seen left
    out of the sealed half and both), the holder's share right with both intervals and the bar's outcome at the
    library where the test is judged (`judged_at`; every relation and half has its row, so no half shapes the rows;
    where the libraries counted end before it, `judged_at` is empty and nothing is judged); the judged units of the
    open and the sealed half."""
    counted, counts, stop = list(before), [], None
    keep = defaultdict(dict)  # wording -> {(relation, gene): (unit, holder, library)}
    tables = {}

    def held(lib, key):
        return FO.held_out(tables[lib].unit_of(key)[1], organism)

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
                xs = [(u, lb) for (r_, _), (u, _h, lb) in keep[wording].items() if r_ == rel and not held(lb, u.key)]
                row[f"{wording}_{rel}_units"] = len(xs)
                row[f"{wording}_{rel}_judged"] = sum(1 for u, lb in xs if tables[lb].get(u.key) is not None
                                                     and tables[lb].get(u.key).kind == "one")
        further = i  # the first library of `order` is the one already judged; the further ones follow it
        here = row[f"{WORDINGS[0]}_same_judged"] >= FRESH_ENOUGH or further >= FRESH_MOST
        row["judged_here"] = int(here)
        counts.append(row)
        if here:
            stop = lib
            break
    cells, judged = [], []
    if not judge:
        return counts, cells, judged
    lineages = lineages or {}
    last = tables[stop] if stop else TR.Table("molecules", {}, Counter())
    for wording in WORDINGS:
        for rel in CT.RELATIONS:
            members = [(u, holder, lib) for (r_, _g), (u, holder, lib) in sorted(keep[wording].items())
                       if r_ == rel] if stop else []
            for half, part, left, _ in CT.halves(members, last, key=lambda m: m[0].key)[0]:
                c, clusters, pairs = Counter(), [], []
                for u, holder, lib in part:
                    g = u["gene_id"]
                    c["units"] += 1
                    x = tables[lib].get(u.key)
                    if x is None or x.kind != "one":
                        c["truth_not_one_gene"] += 1
                        continue
                    c["judged"] += 1
                    pairs.append((u, x))
                    right = x.gene == holder
                    c["holder_right"] += int(right)
                    c["id_right"] += int(x.gene == g)
                    clusters.append((lineages.get(g, g), right))
                    if half != "both":
                        judged.append(dict(organism=organism, relation=rel, wording=wording, half=half, unit=x.unit,
                                           library=lib, gene_id=g, read=u["read"], target=u["target"],
                                           holder=holder, truth_gene=x.gene, truth_detail=x.detail,
                                           holder_right=int(right)))
                n, r = c["judged"], c["holder_right"]
                row = dict(organism=organism, relation=rel, wording=wording, half=half, judged_at=stop or "",
                           units=c["units"], left_out_seen=left, truth_not_one_gene=c["truth_not_one_gene"],
                           judged=n, judged_units=_units(pairs), holder_right=r, id_right=c["id_right"],
                           **_share_row(r, n, clusters, f"first_exception_fresh_continued:{wording}:{rel}"),
                           lineages=len({x for x, _ in clusters}))
                for b in BAR.BARS:
                    row[f"outcome_{b:.2f}"] = BAR.outcome([(r, n)], bar=b)
                decisive = wording == WORDINGS[0] and rel == "same"
                row["word"] = ("holder" if row["outcome_0.90"] == "decides" else "tie") if decisive else ""
                row["note"] = ("not judged: the libraries counted end before the library where the test is judged"
                               if not stop else "the test: for a count matrix, whether the gene that holds the "
                               "transcripts decides; a single identifier keeps the tie" if decisive else
                               "printed beside the test")
                cells.append(row)
    return counts, cells, judged


def first_exception_fresh(reference, tables, before, organisms, lineages=None):
    """The first exception on fresh genes, both wordings declared beforehand: (i) the record names the id itself and
    one other gene holds strictly more of its transcripts of the release read than the id does (content names that
    gene); (ii) the record names the id itself and one other gene holds more than half of them. Units: ids listed at
    the release read and at the target whose gene no library of the earlier measurement judged (`before`:
    {organism: {(gene id, read, target)} that those libraries held, open or sealed}), one per gene at the earliest
    release read at which a library judges it in the class; judged by the molecules of every library. Returns (cells,
    units): per wording, relation, organism and half the judged units, the holder right with Wilson's interval and the
    interval by lineage, and the bar's outcome; per wording, relation and half the outcome over the cells; every
    judged unit of the open and the sealed half."""
    lineages = lineages or {}
    cells, units = [], []
    for org in organisms:
        t = tables.get(("molecules", org))
        if t is None:
            continue
        old_genes = {k[0] for k in before.get(org, set())}
        for wording in WORDINGS:
            best = fresh_class(reference.get(org, ()), t, old_genes, wording)
            for rel in CT.RELATIONS:  # every relation, whatever units there are: no half shapes the rows
                members = [(u, holder) for (r_, _g), (u, holder) in sorted(best.items()) if r_ == rel]
                for half, part, left, _ in CT.halves(members, t, key=lambda m: m[0].key)[0]:
                    c, clusters, judged = Counter(), [], []
                    for u, holder in part:
                        g = u["gene_id"]
                        c["units"] += 1
                        x = t.get(u.key)
                        if x is None or x.kind != "one":
                            c["truth_not_one_gene"] += 1
                            continue
                        c["judged"] += 1
                        judged.append((u, x))
                        right = x.gene == holder
                        c["holder_right"] += int(right)
                        c["id_right"] += int(x.gene == g)
                        clusters.append((lineages.get(org, {}).get(g, g), right))
                        if half != "both":
                            units.append(dict(organism=org, relation=rel, wording=wording, half=half, unit=x.unit,
                                              gene_id=g, read=u["read"], target=u["target"], holder=holder,
                                              holder_transcripts=u["votes"].get(holder, 0),
                                              id_transcripts=u["votes"].get(g, 0), transcripts=u["transcripts"],
                                              truth_gene=x.gene, truth_detail=x.detail, holder_right=int(right)))
                    n, r = c["judged"], c["holder_right"]
                    lo, hi = BAR.wilson(r, n)
                    blo, bhi = BAR.lineage_interval(clusters, seed=f"first_exception_fresh:{wording}:{rel}:{org}")
                    row = dict(organism=org, relation=rel, wording=wording, truth="molecules", half=half,
                               units=c["units"], left_out_seen=left, truth_not_one_gene=c["truth_not_one_gene"],
                               judged=n, judged_units=_units(judged), holder_right=r, id_right=c["id_right"],
                               neither=n - r - c["id_right"], share=round(r / n, 4) if n else "",
                               low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                               lineage_low=round(blo, 4) if n else "", lineage_high=round(bhi, 4) if n else "",
                               lineages=len({x for x, _ in clusters}))
                    for b in BAR.BARS:
                        row[f"cell_{b:.2f}"] = BAR.outcome([(r, n)], bar=b)
                    cells.append(row)
    for rel in CT.RELATIONS:
        for wording in WORDINGS:
            word = None
            for half in FO.HALVES:  # the open half first: its word is the one in force on every half's row
                cs = [(x["holder_right"], x["judged"]) for x in cells if x["organism"] != "all"
                      and x["wording"] == wording and x["relation"] == rel and x["half"] == half]
                out = {b: BAR.outcome(cs, bar=b) if cs else "not_run" for b in BAR.BARS}
                word = word or ("holder" if out[0.90] == "decides" else "tie")
                cells.append(dict(organism="all", relation=rel, wording=wording, truth="molecules", half=half,
                                  judged=sum(n for _, n in cs), holder_right=sum(r for r, _ in cs),
                                  cells_with_30=sum(1 for _, n in cs if n >= BAR.MIN_UNITS),
                                  **{f"outcome_{b:.2f}": out[b] for b in BAR.BARS},
                                  word=word, note="for a count matrix only: whether the tie becomes the gene that "
                                                  "holds the transcripts; a list of genes keeps the tie"))
    return cells, units


def _share_row(right, n, clusters, seed):
    lo, hi = BAR.wilson(right, n)
    blo, bhi = BAR.lineage_interval(clusters, seed=seed)
    return dict(share=round(right / n, 4) if n else "", low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                lineage_low=round(blo, 4) if n else "", lineage_high=round(bhi, 4) if n else "")


def place_where_record_ends_by_molecules(reference, retired_units, tables=None, lineages=None):
    """The identical place where the record ends, judged by molecules. Units: the recount's retired units of both
    halves (`retired_units`: {organism: rows of its units files, each with its `fold`}) that hold enough molecules to
    be judged and whose record ends (no recorded successor), split by `fold.halves` (the recount's unit, its list of
    what was seen). The engine's rule speaks where record and content are silent at the release read and one gene of
    the target lies at the identical place through the chain; against the molecules' top gene of the library (the gene
    of the target that receives most of the unit's single-gene molecules). Beside it, for the same units, the
    recount's place (the old model's exons carried by the chain overlapping one gene of the target by exon bases on
    the strand, or dominated by one). Reach (the rule speaks) and rightness (its gene is the top gene) apart. Through
    a chain the molecules may judge place; within one assembly the matrix forbids it and only reach is printed.
    Beside the reach, where the units go instead: the record names a gene at the release read (the recount's record
    is read at the id's last release), content speaks first, or no one gene lies at the identical place. One line per
    library and half; then the distinct genes of every library (the libraries share genes, so their counts are not
    added), judged by the contests' molecules truth (one gene where every library that judges the gene agrees), per
    half of that truth. Returns (rows, units of the open and the sealed half)."""
    tables, lineages = tables or {}, lineages or {}
    rows, units = [], []
    for org, recs in sorted(retired_units.items()):
        ref = {u.key: u for u in reference.get(org, ()) if u["set"] == "listed"}
        lin = lineages.get(org, {})
        groups, distinct = defaultdict(list), {}
        for r in recs:
            if r.get("judged") != "True" or r.get("record") != "none":
                continue
            key = (r["gene_id"], int(r["a"]), int(r["b"]))
            u = ref.get(key)
            groups[(r["library"], u["relation"] if u else "not_in_reference")].append((r, u, key))
        for (lib, rel), xs in sorted(groups.items()):
            judge = rel in CT.RELATIONS and MX.allowed("molecules", "place", rel) is not None
            for half, part, left in FO.halves(xs, "recount", lambda x: x[0]["gene_id"], lambda x: x[0]["fold"]):
                c, clusters = Counter(), []
                for r, u, key in part:
                    c["units"] += 1
                    if u is None:
                        continue
                    speaks = not u["record"] and not u["content"] and len(u["place"]) == 1
                    c["record_speaks"] += int(bool(u["record"]))
                    c["content_speaks_first"] += int(not u["record"] and bool(u["content"]))
                    c["nothing_speaks_by_place"] += int(not u["record"] and not u["content"] and len(u["place"]) != 1)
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
                        clusters.append((lin.get(u["gene_id"], u["gene_id"]), u["place"][0] == top))
                    if half == "both":
                        continue
                    distinct.setdefault((rel, u["gene_id"]), (u, speaks, wide_one))
                    units.append(dict(organism=org, library=lib, half=half, gene_id=u["gene_id"], read=key[1],
                                      target=key[2], relation=rel, molecules=r["molecules"], rule_speaks=int(speaks),
                                      rule_gene=u["place"][0] if speaks else "", top_gene=top,
                                      recount_place_gene=wide_one, judged_by_matrix=int(judge)))
                row = dict(organism=org, library=lib, relation=rel, half=half, units=c["units"],
                           judged_units=FO.judged_units(part, lambda x: x[0]["gene_id"]), left_out_seen=left,
                           record_speaks=c["record_speaks"], content_speaks_first=c["content_speaks_first"],
                           nothing_speaks_by_place=c["nothing_speaks_by_place"], rule_speaks=c["rule_speaks"],
                           rule_top=c["rule_top"] if judge else "")
                row.update(_share_row(c["rule_top"], c["rule_speaks"], clusters,
                                      f"place_where_record_ends:{org}:{lib}:{rel}") if judge else {})
                row.update({k: c[k] for k in ("recount_place_names", "recount_place_top",
                                              "recount_place_names_where_rule_speaks",
                                              "recount_place_top_where_rule_speaks",
                                              "recount_place_same_gene_as_rule")})
                row["note"] = ("judged: place through a chain" if judge else
                               "within one assembly the molecules may not judge place: reach only")
                rows.append(row)
        t = tables.get(("molecules", org))
        for rel in sorted({k[0] for k in distinct}):
            judge = rel in CT.RELATIONS and MX.allowed("molecules", "place", rel) is not None
            xs = [(u, speaks, wide_one) for (r_, g), (u, speaks, wide_one) in sorted(distinct.items()) if r_ == rel]
            parts = (CT.halves(xs, t, key=lambda x: x[0].key)[0] if t is not None
                     else [(h, [], 0, []) for h in FO.HALVES])
            for half, part, left, _ in parts:
                c, cl, judged = Counter(), [], []
                for u, speaks, wide_one in part:
                    g = u["gene_id"]
                    c["units"] += 1
                    c["rule_speaks"] += int(speaks)
                    c["recount_place_names"] += int(bool(wide_one))
                    x = t.get(u.key) if t is not None else None
                    if x is None or x.kind != "one":
                        c["truth_not_one_gene"] += 1
                        continue
                    c["judged"] += 1
                    judged.append((u, x))
                    c["recount_place_right"] += int(wide_one == x.gene)
                    if speaks:
                        c["rule_judged"] += 1
                        c["rule_right"] += int(u["place"][0] == x.gene)
                        cl.append((lin.get(g, g), u["place"][0] == x.gene))
                row = dict(organism=org, library="distinct genes of every library (the contests' molecules truth)",
                           relation=rel, half=half, units=c["units"], rule_speaks=c["rule_speaks"],
                           truth_not_one_gene=c["truth_not_one_gene"], judged=c["judged"],
                           judged_units=_units(judged), left_out_seen=left, rule_judged=c["rule_judged"],
                           rule_right=c["rule_right"] if judge else "")
                row.update(_share_row(c["rule_right"], c["rule_judged"], cl,
                                      f"place_where_record_ends:{org}:all:{rel}") if judge else {})
                row.update(recount_place_names=c["recount_place_names"], recount_place_right=c["recount_place_right"],
                           note="judged: place through a chain" if judge else
                           "within one assembly the molecules may not judge place: reach only")
                rows.append(row)
    return rows, units


def scheme_rules(readings, units_path, genes=None):
    """The scheme rules judged by the paper's own lead variants (the association experiment's truth of place, its
    `score.place`): per relation, reading (the scheme's database and the database it embeds) and half (`half`: the
    association experiment's fold, a unit open where it does not hold it out, `held_out` 0; its list of what was seen,
    by paper), the units read, those whose reading names one gene, several, or none, and of those naming one gene the
    shares whose gene holds a lead variant (`on`), is on or nearest to one (`nearest`) or lies within 1 Mb of one
    (`within_1mb`), each with Wilson's interval and a bootstrap over papers, and the bar's outcome at each. Returns
    (rows, units)."""
    from idtrack_reproducibility.experiments.uc_gwas import score as GS

    MX.judge("lead_variant", "keys", how="other")
    MX.judge("lead_variant", "keys", how="committee")
    genes = genes or GS.Genes()
    pos = {}
    with gzip.open(units_path, "rt", newline="") as f:
        for u in csv.DictReader(f, delimiter="\t"):
            pos[(u["pmid"], u["string"])] = (GS.positions(u["positions"]), "open" if u["held_out"] == "0" else "sealed")
    strengths = (("on", ("on",)), ("nearest", ("on", "nearest")), ("within_1mb", ("on", "nearest", "near")))
    per, units = defaultdict(list), []
    for r in readings:
        found = pos.get((r["pmid"], r["string"]))
        if found is None:
            continue
        p, half = found
        answer = [g for g in r["genes"].split(";") if g]
        outcome, _ = GS.place(answer, p, genes)
        x = dict(r, outcome=outcome, half=half)
        units.append(x)
        for cls in (f"{r['scheme']}:{r['database']}", "every reading"):
            per[(r["relation"], cls)].append(x)
    rows = []
    for (rel, cls), all_xs in sorted(per.items()):
        for half, xs, left in FO.halves(all_xs, "uc_gwas", lambda x: x["pmid"], lambda x: x["half"]):
            if half == "open" and not xs:  # a row of the open half only where its papers hold readings of the cell
                continue
            one = [x for x in xs if x["outcome"] not in ("none", "tie", "no_place")]
            row = dict(relation=rel, cls=cls, truth="lead_variant", half=half, units=len(xs),
                       papers=len({x["pmid"] for x in xs}), judged_units=FO.judged_units(one, lambda x: x["pmid"]),
                       left_out_seen=left,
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
    """Each database's rightness as a key, where a truth may judge it, per organism, relation, truth, database and half
    of the truth (`half`): (1) keys speaking first (record, content and the identical place silent, keys naming one
    gene), over the units whose gene that database's record names (`alone`: the units it alone names it for), the cells
    with at least `bar.MIN_UNITS` judged units on the open half (every half of them printed); (2) keys as a separator of
    recorded successors, the units the contest judged (`separator_units`: its judged units of the open and the sealed
    half, those seen included, each with its `half` and `unit`), every database. The committees never judge a unit whose
    gene the committee's own record names (the matrix). A cell has a row of the open half only where the open half
    judged units in it, so that no unit of the sealed half makes a published row."""
    from idtrack_reproducibility.experiments.contests import truths as TRS

    cells = defaultdict(list)  # (statement, organism, relation, truth, database) -> [(unit, half, right, alone)]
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
                unit, half = tables[(tname, org)].unit_of(u.key)
                for d in dbs:
                    cells[("keys_first", org, u["relation"], tname, d)].append(
                        (unit, half, int(t.gene == g), len(dbs) == 1))
    by = {(o, u["gene_id"], u["read"], u["target"]): u for o, us in reference.items() for u in us}
    for r in separator_units:
        if r["truth"] not in ("sequence", "committees", "molecules"):
            continue
        u = by.get((r["organism"], r["gene_id"], int(r["read"]), int(r["target"])))
        if u is None:
            continue
        dbs = set(u.get("keys_by", {}).get(r["side"], ()))
        for d in dbs:
            cells[("keys_as_separator", r["organism"], r["relation"], r["truth"], d)].append(
                (r["unit"], r["half"], int(r["side"] == r["truth_gene"]), len(dbs) == 1))
    rows = []
    for (what, org, rel, tname, d), xs in sorted(cells.items()):
        parts = FO.halves(xs, TRS.EXPERIMENTS[tname], lambda x: x[0], lambda x: x[1])
        if what == "keys_first" and len(parts[0][1]) < BAR.MIN_UNITS:  # the cell is printed by its open half's size
            continue
        for half, part, left in parts:
            if half == "open" and not part:  # a separator's cell has a row of the open half where it judged units
                continue
            n, right = len(part), sum(x[2] for x in part)
            lo, hi = BAR.wilson(right, n)
            rows.append(dict(statement=what, organism=org, relation=rel, truth=tname, database=d, half=half,
                             judged=n, judged_units=FO.judged_units(part, lambda x: x[0]), left_out_seen=left,
                             right=right, share=round(right / n, 4) if n else "",
                             low=round(lo, 4) if n else "", high=round(hi, 4) if n else "",
                             alone_judged=sum(1 for x in part if x[3]),
                             alone_right=sum(x[2] for x in part if x[3])))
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


def write_all(base, reference, tables, lineages, committees_folder, truth_store, committee_db=None, organisms=()):
    """Every table of this module, each as its published file and its sealed twin (`contest.write_twins`)."""
    out = os.path.join(base, "tables")
    orgs = list(organisms or reference)
    CT.write_twins(os.path.join(out, "right_copy_paired.tsv"), right_copy_paired(reference, tables), orgs)
    CT.write_twins(os.path.join(out, "first_exception_detector.tsv"), first_exception_detector(reference, tables), orgs)
    CT.write_twins(os.path.join(out, "first_exception_authorities.tsv"),
                   first_exception_authorities(reference, committees_folder, truth_store), orgs)
    CT.write_twins(os.path.join(out, "record_one_successor.tsv"), record_one_successor(reference, tables), orgs)
    CT.write_twins(os.path.join(out, "first_speaks.tsv"), first_speaks(reference, tables, committee_db), orgs)
