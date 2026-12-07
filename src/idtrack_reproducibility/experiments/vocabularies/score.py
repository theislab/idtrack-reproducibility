"""Score the vocabularies experiment from the store: the table of lists, the cards, fates, doubled genes, coverage and
what a dataset feeds each model.

    python -m idtrack_reproducibility.experiments.vocabularies.score --data <data root> --truth <truth dir> --label <version>

Reads only stored files (the lists, the dating, the per-line answers of `answers.py`, the datasets' counts, the GTF
tables of the truth store for the names of a release) and writes `<data>/experiments/vocabularies/derived/scores/`.

Routes of the coverage (per-line in `answers.py`, joined here):

- `own`: the model's own matching rule (`OWN_RULE`): an exact gene id; an exact symbol; a symbol ignoring letter case;
  Geneformer V2's collapsing dictionary (`own_dictionary`: the id upper-cased, looked up in the dictionary, kept where
  the value is a token, as its tokenizer does);
- `recipe`: the two-line recipe: by gene id; where the id gives no token, by exact symbol;
- `walk`: the release-aware baseline: the dataset read at its own release, joined by gene id after Ensembl's
  gene-level record walked from that release to the vocabulary's (every successor kept; several are a tie, no single
  token);
- `idtrack_recorded`, `idtrack_inferred`: IDTrack (the version `--label` names) from the dataset's release to the vocabulary's.

A route feeds a column to a token when its answer is one gene whose id (a gene-id vocabulary) or whose name at the
vocabulary's release (a symbol vocabulary) is a token. The three classes of input, by the model's own rule against a
reference route X (walk, or IDTrack): `dropped` (no token), `false_zero` (a token the own rule leaves unfed although X
feeds it from a measured column), `other_gene` (the own rule feeds the column to a token while X gives one gene that
is not that token's gene).

The fates, the coverage and the classes of input are written for the open half, the sealed half and both (`half`;
`fold.halves` over the identifier strings, the fold's unit: the sealed half leaves out the strings on the fold's list
of what was seen), each row with its judged strings (`judged_units`) and the strings it left out (`left_out_seen`).
The rows of IDTrack's routes on the halves held out (`fold.held_out`) lie in sealed twins beside the tables
(`fates_sealed.tsv`, `coverage_sealed.tsv`, `inputs_sealed.tsv`, `merged_tokens_sealed.tsv.gz`), declared sealed; the
published tables, the cards and the doubled genes hold IDTrack's open half and every other route on every half.

IDTrack's own dating of a list (`idtrack_band` of the table of lists) has the list as its unit (`list_fold`: the fold
of the roster's `list_id`): the table carries each list's `fold`, gives the band of the open lists, and the rows of the
lists held out lie whole in its sealed twin `table_sealed.tsv` (`table_twins`); their cards carry no band.
"""
import argparse
import collections
import csv
import gzip
import json
import math
import os

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.vocabularies import answers as A
from idtrack_reproducibility.experiments.vocabularies import roster
from idtrack_reproducibility.experiments.vocabularies.date import read_tokens
from idtrack_reproducibility.experiments.vocabularies.profiles import Presence
from idtrack_reproducibility.target import TARGET

OWN_RULE = {"gf_v1": "exact_id", "gf_v2": "exact_id", "nicheformer": "exact_id", "tahoe_x1": "exact_id",
            "transcriptformer_sapiens": "exact_id", "hlca_scarches": "exact_id", "scgpt_vocab": "exact_symbol",
            "scfoundation": "exact_symbol", "cellfm": "exact_symbol", "celltypist_immune_low": "exact_symbol",
            "uce": "casefold_symbol"}
ZERO_FILL = {"scfoundation", "hlca_scarches"}  # unmatched vocabulary genes enter as zeros (their code, as read)
SMALL = set(roster.design()["doubled"]["small_rna_biotypes"])
EXPERIMENT = "vocabularies"  # the fold's list of what was seen (`fold.seen`) is read for this experiment's units
ORGANISM = "homo_sapiens"  # the lists IDTrack is asked about (`answers.py`)
# The sources each route reads (`experiments/composed.py`; IDTrack's routes are IDTrack's by name): `own` and
# `own_dictionary` the model's own rule and dictionaries; `walk` Ensembl's record; `recipe` the vocabulary's id, else
# the name Ensembl's tables of the vocabulary's releases give (a symbol vocabulary: Ensembl's name of the id, else the
# symbol as written): Ensembl's annotation alone, one source. No route here is composed.
ROUTE_SOURCES = {"own": ("model",), "own_dictionary": ("model",), "recipe": ("ensembl",), "walk": ("ensembl",)}


def halves(items, unit_of, half_of):
    """[(half, its items, units left out)] (`fold.halves`)."""
    return FO.halves(items, EXPERIMENT, unit_of, half_of)


def held(row, route="route"):
    """Whether a summary row lies in the sealed twin: a sealed route (`composed.sealed`: IDTrack's; none here is
    composed) on a half held out (`fold.held_out`)."""
    return CO.sealed(ROUTE_SOURCES, row[route]) and FO.held_out(row["half"], ORGANISM)


def write_twins(path, rows, route="route", cols=None):
    """`rows` into `path` and its sealed twin (`<name>_sealed.<ext>`, the rows `held`), in the same columns; returns
    the published rows."""
    ext = ".tsv.gz" if path.endswith(".tsv.gz") else ".tsv"
    keep = [r for r in rows if not held(r, route)]
    cols = cols or (list(rows[0]) if rows else None)
    write_tsv(path, keep, cols)
    write_tsv(path[:-len(ext)] + "_sealed" + ext, [r for r in rows if held(r, route)], cols)
    return keep


def clopper_pearson(k, n, alpha=0.05):
    from scipy.stats import beta
    if n == 0:
        return (math.nan, math.nan)
    lo = 0.0 if k == 0 else beta.ppf(alpha / 2, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1 - alpha / 2, k + 1, n - k)
    return (lo, hi)


def wilson(k, n, z=1.959964):
    if n == 0:
        return (math.nan, math.nan)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return (max(0.0, c - h), min(1.0, c + h))


def read_answers(path):
    with gzip.open(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def gtf_names(truth, release):
    """(id -> name, name -> {ids}) of a release's GTF table (every sequence)."""
    path = os.path.join(truth, "homo_sapiens", "gtf", f"genes_{release}.tsv.gz")
    id2n, n2id = {}, collections.defaultdict(set)
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            id2n[r["gene_id"]] = r["gene_name"]
            if r["gene_name"]:
                n2id[r["gene_name"]].add(r["gene_id"])
    return id2n, n2id


def write_tsv(path, rows, cols=None):
    cols = cols or (list(rows[0].keys()) if rows else [])
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "wt") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


class Ctx:
    def __init__(self, data, truth, label):
        self.data, self.truth, self.label = data, truth, label
        self.out = os.path.join(data, "experiments", "vocabularies", "derived", "scores")
        os.makedirs(self.out, exist_ok=True)
        self.ans = os.path.join(data, "experiments", "vocabularies", "derived", "answers")
        self.P = Presence(data, "homo_sapiens")
        self.roster = {r["list_id"]: r for r in roster.read()}
        self.targets = A.vocab_targets(data)
        self._names = {}
        self._id_tables = {}
        self.lists = {}
        path = os.path.join(data, "experiments", "vocabularies", "derived", "lists", "lists.tsv")
        with open(path) as fh:
            self.listinfo = {r["list_id"]: r for r in csv.DictReader(fh, delimiter="\t")}

    def names(self, r):
        if r not in self._names:
            self._names[r] = gtf_names(self.truth, r)
        return self._names[r]

    def vocab_name(self, lid, V, gid):
        """The name a gene id has in a symbol vocabulary's own id table, else in Ensembl's table of release V."""
        table = A.VOCAB_ID_TABLE.get(lid)
        if table:
            if table not in self._id_tables:
                self._id_tables[table] = {t["token"]: t["paired"] for t in self.tokens(table)}
            return self._id_tables[table].get(gid, "")
        return self.names(V)[0].get(gid, "")

    def tokens(self, lid):
        if lid not in self.lists:
            self.lists[lid] = read_tokens(self.data, lid)
        return self.lists[lid]

    def is_small(self, gid):
        rec = self.P.genes.get(gid)
        return rec is not None and rec.biotype in SMALL

    def ever_primary(self, gid):
        return bool(self.P.seqmask(gid, "chrom") | self.P.seqmask(gid, "scaffold"))

    def grch37_only(self, gid):
        m = self.P.gene_mask.get(gid, 0)
        return bool(m) and m < self.P.bit(76)

    def primary_from_76(self, gid):
        return bool((self.P.seqmask(gid, "chrom") | self.P.seqmask(gid, "scaffold")) >> (76 - self.P.first))


# ---------- fates and doubled genes ----------

def cause(ctx, a, b, at=()):
    """The cause of two tokens that reach one gene (design.toml, [doubled]); `at`: the vocabulary's release(s)."""
    if ((ctx.grch37_only(a) and ctx.ever_primary(a) and ctx.primary_from_76(b))
            or (ctx.grch37_only(b) and ctx.ever_primary(b) and ctx.primary_from_76(a))):
        return "assembly"
    if not ctx.ever_primary(a) or not ctx.ever_primary(b):
        return "alt_copy"
    if ctx.is_small(a) != ctx.is_small(b):
        return "small_rna"
    if any(ctx.P.gene_mask.get(a, 0) & ctx.P.bit(r) and ctx.P.gene_mask.get(b, 0) & ctx.P.bit(r) for r in at):
        return "merged_later"
    return "other"


ORDER = ["assembly", "alt_copy", "small_rna", "merged_later", "other"]


def fates(ctx):
    walk = read_answers(os.path.join(ctx.ans, "fate_walk.tsv.gz"))
    idt = read_answers(os.path.join(ctx.ans, f"fate_idtrack_{ctx.label}.tsv.gz"))
    rows, doubled_rows, pairs = [], [], []
    by = collections.defaultdict(list)
    for r in walk + idt:
        by[(r["list_id"], r["route"])].append(r)
    id_target = set(ctx.names(TARGET)[0])
    for (lid, route), rs in sorted(by.items()):
        id_rs = [r for r in rs if r["query"].startswith("ENSG")]
        sym_rs = [r for r in rs if not r["query"].startswith("ENSG")]
        query, fold_of = (lambda r: r["query"]), (lambda r: r["fold"])
        sym_halves = {h: (sel, left) for h, sel, left in halves(sym_rs, query, fold_of)}
        for half, sel, left in halves(id_rs, query, fold_of):
            c = collections.Counter()
            for r in sel:
                ans = r["answer"].split()
                if r["status"] == "one" and ans == [r["query"]]:
                    c["same_id"] += 1
                elif r["status"] == "one":
                    c["replaced"] += 1
                elif r["status"] == "tie":
                    c["several"] += 1
                else:
                    c["none"] += 1
            groups = collections.defaultdict(list)
            for r in sel:
                if r["status"] == "one":
                    groups[r["answer"]].append(r["query"])
            gcause = collections.Counter()
            for g, toks in groups.items():
                if len(toks) < 2:
                    continue
                cs = {cause(ctx, a, b, ctx.targets.get(lid, ())) for i, a in enumerate(toks) for b in toks[i + 1:]}
                first = next(x for x in ORDER if x in cs)
                gcause[first] += 1
                if half == ("both" if route == "walk" else "open"):
                    pairs.append(dict(list_id=lid, route=route, gene_target=g,
                                      name_target=ctx.names(TARGET)[0].get(g, ""),
                                      tokens=" ".join(sorted(toks)), cause=first, causes=" ".join(sorted(cs))))
            rows.append(dict(list_id=lid, route=route, half=half, kind="gene_id", n=len(sel), **{k: c[k] for k in
                             ("same_id", "replaced", "several", "none")},
                             genes_with_two_tokens=sum(gcause.values()),
                             **{f"two_tokens_{k}": gcause[k] for k in ORDER},
                             judged_units=FO.judged_units(sel, query), left_out_seen=left))
            if sym_rs and route != "walk":
                sel, left = sym_halves[half]
                id2n_target, n2id_target = ctx.names(TARGET)
                c = collections.Counter()
                for r in sel:
                    ans = r["answer"].split()
                    holders = n2id_target.get(r["query"], set())
                    if r["status"] == "one":
                        nm = id2n_target.get(ans[0], "")
                        if nm == r["query"]:
                            c["same_symbol"] += 1
                        elif not nm:
                            c["unnamed_at_target"] += 1
                        elif holders:
                            c["symbol_now_another_gene"] += 1
                        else:
                            c["renamed"] += 1
                    elif r["status"] == "tie":
                        c["several"] += 1
                    else:
                        c["none"] += 1
                rows.append(dict(list_id=lid, route=route, half=half, kind="symbol", n=len(sel), **c,
                                 judged_units=FO.judged_units(sel, query), left_out_seen=left))
    sym_present = []
    for lid in A.VOCABS:
        toks = [t["token"] for t in ctx.tokens(lid) if t["kind"] == "symbol"]
        if toks:
            n2 = ctx.names(TARGET)[1]
            sym_present.append(dict(list_id=lid, n=len(toks), name_at_target=sum(1 for t in toks if t in n2),
                                    not_a_name_at_target=sum(1 for t in toks if t not in n2)))
    rows = write_twins(os.path.join(ctx.out, "fates.tsv"), rows, cols=[
        "list_id", "route", "half", "kind", "n", "same_id", "replaced", "several", "none", "same_symbol", "renamed",
        "unnamed_at_target", "symbol_now_another_gene", "genes_with_two_tokens"] + [f"two_tokens_{k}" for k in ORDER] + [
        "judged_units", "left_out_seen"])
    write_tsv(os.path.join(ctx.out, "doubled_genes.tsv.gz"), pairs)
    write_tsv(os.path.join(ctx.out, "symbols_at_target.tsv"), sym_present)
    return rows, pairs


# ---------- coverage and inputs ----------

def token_index(ctx, lid):
    toks = ctx.tokens(lid)
    ids = {t["token"] for t in toks if t["kind"] == "gene_id"}
    syms = {t["token"] for t in toks if t["kind"] == "symbol"}
    return ids, syms


def feed_from_answer(ctx, lid, answers_by_v, ids, syms, tok_of):
    """The token(s) a route's answers feed, over the vocabulary's release(s): a set (empty: none or a tie)."""
    out = set()
    for V, (status, ans) in answers_by_v.items():
        if status != "one":
            continue
        g = ans[0]
        if ids and g in ids:
            out.add(g)
        if syms:
            t = tok_of(ctx.vocab_name(lid, V, g))
            if t:
                out.add(t)
    return out


def own_feed(ctx, lid, gid, sym, ids, syms, casefold, gf_dict):
    rule = OWN_RULE[lid]
    if rule == "exact_id":
        return {gid} if gid in ids else set()
    if rule == "exact_symbol":
        return {sym} if sym in syms else set()
    if rule == "casefold_symbol":
        t = casefold.get(sym.lower())
        return {t} if t else set()
    if rule == "dictionary":
        t = gf_dict.get(gid.upper())
        return {t} if t in ids else set()
    return set()


def gid_of(col):
    """The unit of a dataset's column (gene id, name): its gene id, the identifier string."""
    return col[0]


def coverage(ctx):
    design = roster.design()
    rows, inputs, merged_rows = [], [], []
    gf_dict = {t["token"]: t["paired"] for t in ctx.tokens("gf_v2_dict")}
    counts = {}
    for d in A.DATASETS:
        with gzip.open(os.path.join(ctx.data, "experiments", "vocabularies", "derived", "datasets", f"{d}.tsv.gz"),
                       "rt") as fh:
            counts[d] = {r["token"]: r for r in csv.DictReader(fh, delimiter="\t")}
    for R in design["coverage"]["releases"]:
        walk = read_answers(os.path.join(ctx.ans, f"coverage_walk_{R}.tsv.gz"))
        ip = os.path.join(ctx.ans, f"coverage_{R}_idtrack_{ctx.label}.tsv.gz")
        idt = read_answers(ip) if os.path.exists(ip) else []
        ans = collections.defaultdict(dict)  # (route, query) -> {V: (status, [ids])}
        fold = {}
        for r in walk + idt:
            ans[(r["route"], r["query"])][int(r["to_release"])] = (r["status"], r["answer"].split())
            fold[r["query"]] = r["fold"]
        id2n_R = ctx.names(R)[0]
        ensembl_ids = sorted(id2n_R)
        columns = {f"ensembl_{R}": [(g, id2n_R.get(g, "")) for g in ensembl_ids]}
        for d, dr in A.DATASETS.items():
            if dr == R:
                columns[d] = [(t["token"], t["paired"]) for t in ctx.tokens(d)]
        for lid in A.COVERAGE_VOCABS:
            ids, syms = token_index(ctx, lid)
            if OWN_RULE[lid] == "exact_id":  # the kind the model reads; tokens of another kind are never fed
                syms = set()
            else:
                ids = set()
            vocab = ids | syms
            casefold = {}
            for s in sorted(syms):
                casefold.setdefault(s.lower(), s)
            if OWN_RULE[lid] == "casefold_symbol":
                def tok_of(name, casefold=casefold):
                    return casefold.get(name.lower()) if name else None
            else:
                def tok_of(name, syms=syms):
                    return name if name in syms else None
            Vs = ctx.targets[lid]
            for dname, cols in columns.items():
                feeds = {}
                routes = ["own", "recipe", "walk", "idtrack_recorded", "idtrack_inferred"]
                if lid == "gf_v2":
                    routes.insert(1, "own_dictionary")
                for route in routes:
                    f = {}
                    for gid, sym in cols:
                        if route == "own":
                            f[gid] = own_feed(ctx, lid, gid, sym, ids, syms, casefold, gf_dict)
                        elif route == "own_dictionary":
                            t = gf_dict.get(gid.upper())
                            f[gid] = {t} if t in ids else set()
                        elif route == "recipe":
                            if ids:
                                t = {gid} if gid in ids else set()
                                if not t and sym:
                                    cand = set().union(*(ctx.names(V)[1].get(sym, set()) for V in Vs)) & ids
                                    t = cand if len(cand) == 1 else set()
                            else:
                                t = set()
                                for V in Vs:
                                    x = tok_of(ctx.vocab_name(lid, V, gid))
                                    if x:
                                        t.add(x)
                                if not t and tok_of(sym):
                                    t = {tok_of(sym)}
                            f[gid] = t
                        else:
                            a = {V: ans.get((route, gid), {}).get(V, ("none", [])) for V in Vs}
                            f[gid] = feed_from_answer(ctx, lid, a, ids, syms, tok_of)
                    feeds[route] = f
                for route, f in feeds.items():
                    for half, part, left in halves(cols, gid_of, lambda c: fold.get(c[0]) or FO.fold(c[0])):
                        sel = [g for g, _ in part]
                        reached = set().union(*(f[g] for g in sel)) if sel else set()
                        matched = sum(1 for g in sel if f[g])
                        inv = collections.defaultdict(list)
                        for g in sel:
                            for t in f[g]:
                                inv[t].append(g)
                        tok_cols = {t: len(gs) for t, gs in inv.items()}
                        rows.append(dict(vocab=lid, dataset=dname, release=R, vocab_release="+".join(map(str, Vs)),
                                         route=route, half=half, columns=len(sel), columns_fed=matched,
                                         vocab_size=len(vocab), tokens_reached=len(reached),
                                         share_vocab=round(len(reached) / len(vocab), 6) if vocab else "",
                                         tokens_fed_by_two_or_more=sum(1 for v in tok_cols.values() if v > 1),
                                         judged_units=len(set(sel)), left_out_seen=left))
                        if half == "both" or (route.startswith("idtrack") and half == "open"):
                            for t, k in tok_cols.items():
                                if k > 1:
                                    src = inv[t]
                                    merged_rows.append(dict(vocab=lid, dataset=dname, route=route, half=half, token=t,
                                                            columns=" ".join(src),
                                                            small_rna_columns=sum(1 for g in src if ctx.is_small(g))))
                print("coverage", R, lid, dname, flush=True)
                if dname in counts:
                    inputs.extend(input_classes(ctx, lid, dname, cols, feeds, counts[dname], fold, vocab))
    rows = write_twins(os.path.join(ctx.out, "coverage.tsv"), rows)
    inputs = write_twins(os.path.join(ctx.out, "inputs.tsv"), inputs, route="reference")
    write_twins(os.path.join(ctx.out, "merged_tokens.tsv.gz"), merged_rows)
    return rows, inputs


def input_classes(ctx, lid, dname, cols, feeds, cnt, fold, vocab):
    """The three classes of input by the own rule against each reference route, on a vendor dataset with counts."""
    out = []
    own = feeds["own"]
    tot = sum(int(r["counts"]) for r in cnt.values()) or 1
    cells = int(next(iter(cnt.values()))["cells"])
    for ref in ("walk", "idtrack_recorded", "idtrack_inferred"):
        X = feeds[ref]
        for half, part, left in halves(cols, gid_of, lambda c: fold.get(c[0]) or FO.fold(c[0])):
            sel = [g for g, _ in part]
            measured = [g for g in sel if int(cnt[g]["counts"]) > 0]
            dropped = [g for g in measured if not own[g]]
            restorable = [g for g in dropped if X[g]]
            own_tokens = set().union(*(own[g] for g in sel)) if sel else set()
            x_tokens = {}
            for g in measured:
                for t in X[g]:
                    x_tokens.setdefault(t, g)
            false_zero = sorted(t for t in x_tokens if t not in own_tokens)
            other = [g for g in measured if own[g] and X[g] and not (own[g] & X[g])]

            tot = sum(int(cnt[g]["counts"]) for g in sel) or 1  # the half's own counts and rank positions
            top_all = sum(int(cnt[g]["top100"]) for g in sel) or 1

            def share(gs):
                return round(sum(int(cnt[g]["counts"]) for g in gs) / tot, 6)

            def common(gs):
                return sum(1 for g in gs if float(cnt[g]["detected"]) >= 0.1)

            def top(gs):
                return round(sum(int(cnt[g]["top100"]) for g in gs) / top_all, 6)

            fz_cols = [x_tokens[t] for t in false_zero]
            out.append(dict(vocab=lid, dataset=dname, reference=ref, half=half, zero_fill=lid in ZERO_FILL,
                            measured_columns=len(measured), dropped=len(dropped), dropped_counts_share=share(dropped),
                            dropped_common=common(dropped), dropped_top100_share=top(dropped),
                            dropped_restorable_by_ref=len(restorable), restorable_counts_share=share(restorable),
                            restorable_common=common(restorable),
                            top_restorable=" ".join(f"{cnt[g]['symbol']}->{'/'.join(sorted(X[g]))}:{cnt[g]['counts']}" for g in
                                                    sorted(restorable, key=lambda g: -int(cnt[g]["counts"]))[:8]),
                            false_zero_tokens=len(false_zero), false_zero_counts_share=share(fz_cols),
                            false_zero_common=common(fz_cols),
                            other_gene_columns=len(other), other_gene_counts_share=share(other),
                            other_gene_common=common(other),
                            top_dropped=" ".join(f"{cnt[g]['symbol']}:{cnt[g]['counts']}" for g in
                                                 sorted(dropped, key=lambda g: -int(cnt[g]["counts"]))[:8]),
                            top_false_zero=" ".join(f"{t}<-{cnt[x_tokens[t]]['symbol']}:{cnt[x_tokens[t]]['counts']}"
                                                    for t in sorted(false_zero, key=lambda t: -int(cnt[x_tokens[t]]["counts"]))[:8]),
                            top_other_gene=" ".join(f"{cnt[g]['symbol']}->{'/'.join(sorted(own[g]))}(ref:{'/'.join(sorted(X[g]))}):{cnt[g]['counts']}"
                                                    for g in sorted(other, key=lambda g: -int(cnt[g]["counts"]))[:8]),
                            judged_units=len(set(sel)), left_out_seen=left))
    return out


# ---------- the table, the cards, the portal's releases ----------

def pick_dating(rows, lid):
    mine = [r for r in rows if r["list_id"] == lid and r["organism"] == "homo_sapiens"]
    if not mine:
        mine = [r for r in rows if r["list_id"] == lid]
    pref = {("gene_id", "primary"): 0, ("gene_id", "all"): 1, ("gene_id_unversioned", "primary"): 2,
            ("symbol", "named"): 3, ("protein_id", "all"): 4, ("versioned_gene_id", "all"): 5, ("symbol", "all"): 6}
    mine = [r for r in mine if (r["kind"], r["basis"]) in pref]
    mine.sort(key=lambda r: (pref[(r["kind"], r["basis"])], -int(r["n"])))
    big = [r for r in mine if int(r["n"]) >= 0.5 * max(int(x["n"]) for x in mine)] if mine else []
    return big[0] if big else None


def alt_copies(ctx, lid):
    """Gene-id tokens never on the primary assembly (patch or haplotype genes), and how many of them carry, at their
    last release, the name of another token of the list that is on the primary assembly (a copy beside its gene)."""
    toks = [t["token"] for t in ctx.tokens(lid) if t["kind"] == "gene_id" and t["organism"] == "homo_sapiens"]
    alt = [t for t in toks if ctx.P.gene_mask.get(t) and not ctx.ever_primary(t)]
    alts = set(alt)
    prim = {ctx.P.genes[t].name for t in toks if t in ctx.P.genes and t not in alts and ctx.P.genes[t].name}
    return len(alt), sum(1 for t in alt if ctx.P.genes[t].name and ctx.P.genes[t].name in prim)


def list_fold(list_id):
    """The half of a list, the unit of IDTrack's dating of it (`answers.py`, `dating_idtrack_<label>.tsv`): the fold of
    the roster's `list_id`."""
    return FO.fold(list_id)


def table_twins(table):
    """(the published table, its sealed twin) of the table of lists: a list of a half held out (`fold.held_out` of its
    `fold`) keeps its row in the published table without IDTrack's band, and lies whole in the twin."""
    held_rows = [r for r in table if FO.held_out(r["fold"], ORGANISM)]
    published = [dict(r, idtrack_band="") if FO.held_out(r["fold"], ORGANISM) else r for r in table]
    return published, held_rows


def table_and_cards(ctx, fate_rows, pairs):
    path = os.path.join(ctx.data, "experiments", "vocabularies", "derived", "dating", "overlap.tsv")
    with open(path) as fh:
        ov = list(csv.DictReader(fh, delimiter="\t"))
    idt = {}
    p = os.path.join(ctx.ans, f"dating_idtrack_{ctx.label}.tsv")
    if os.path.exists(p):
        with open(p) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                idt[(r["list_id"], r["kind"])] = r
    table = []
    cards_dir = os.path.join(ctx.out, "cards")
    os.makedirs(cards_dir, exist_ok=True)
    for lid, ro in ctx.roster.items():
        info = ctx.listinfo.get(lid, {})
        d = pick_dating(ov, lid)
        row = dict(list_id=lid, fold=list_fold(lid), cls=ro["cls"], name=ro["name"], key=ro["key"],
                   status=info.get("status", "not stored"),
                   sha256=info.get("sha256", ""), tokens=info.get("tokens", ""), stated=ro["stated_release"],
                   stated_kind=ro["stated_kind"], statement_source=ro["statement_source"])
        if d:
            look = "gene_id" if d["kind"].startswith("gene_id") else d["kind"]
            it = idt.get((lid, "gene_id" if look == "gene_id" else look))
            row.update(dated_kind=d["kind"], dated_basis=d["basis"], dated_range=d["range"], best_releases=d["best_releases"],
                       best_share=d["best_share"], fit=d["cls"], dated=d["dated"], tokens_of_no_release=d["no_release"],
                       never_coexist=d["never_coexist"], alt_only_ids=d["alt_only_ids"],
                       stated_in_range=d["stated_in_range"], releases_from_target=d["releases_from_target"],
                       years_from_target=d["years_from_target"], idtrack_band=it["band"] if it else "")
        if row["status"] == "read" and ro["organism"].startswith("homo_sapiens"):
            n_alt, n_alt_named = alt_copies(ctx, lid)
            row.update(alt_copies_named_like_a_primary_token=n_alt_named)
        f = [r for r in fate_rows if r["list_id"] == lid and r["route"] == "walk" and r["half"] == "both"
             and r["kind"] == "gene_id"]
        if f:
            row.update(fate_same_id=f[0]["same_id"], fate_replaced=f[0]["replaced"], fate_several=f[0]["several"],
                       fate_none=f[0]["none"], two_tokens_assembly=f[0]["two_tokens_assembly"],
                       two_tokens_alt_copy=f[0]["two_tokens_alt_copy"], two_tokens_small_rna=f[0]["two_tokens_small_rna"],
                       two_tokens_merged_later=f[0]["two_tokens_merged_later"], two_tokens_other=f[0]["two_tokens_other"])
        table.append(row)
        if row.get("sha256"):
            card = dict(row, idtrack_band="") if FO.held_out(row["fold"], ORGANISM) else dict(row)
            card["fates_by_route"] = [r for r in fate_rows if r["list_id"] == lid]
            card["doubled_by_record"] = [p for p in pairs if p["list_id"] == lid and p["route"] == "walk"]
            card["roster"] = ro
            with open(os.path.join(cards_dir, f"{row['sha256']}.json"), "w") as fh:
                json.dump(card, fh, indent=1, sort_keys=True, default=str)
    published, held_rows = table_twins(table)
    cols = ["list_id", "fold", "cls", "name", "key", "status", "sha256", "tokens", "stated", "stated_kind", "dated_kind",
            "dated_basis", "dated_range", "best_releases", "best_share", "fit", "dated", "tokens_of_no_release",
            "never_coexist", "alt_only_ids", "stated_in_range", "releases_from_target", "years_from_target",
            "idtrack_band",
            "alt_copies_named_like_a_primary_token", "fate_same_id", "fate_replaced", "fate_several", "fate_none",
            "two_tokens_assembly", "two_tokens_alt_copy", "two_tokens_small_rna", "two_tokens_merged_later",
            "two_tokens_other", "statement_source"]
    write_tsv(os.path.join(ctx.out, "table.tsv"), published, cols=cols)
    write_tsv(os.path.join(ctx.out, "table_sealed.tsv"), held_rows, cols=cols)
    # validation against the makers' statements: k of n with exact intervals
    val = []
    for kind in ("stated", "pin", "any"):
        sel = [r for r in table if r.get("stated_in_range") in ("yes", "no")
               and (kind == "any" or r["stated_kind"] == kind)]
        k = sum(1 for r in sel if r["stated_in_range"] == "yes")
        lo, hi = clopper_pearson(k, len(sel))
        narrow = sum(1 for r in sel if r.get("dated") == "yes" and r["stated_in_range"] == "yes")
        val.append(dict(statement=kind, n=len(sel), holds=k, lo=round(lo, 4), hi=round(hi, 4), dated_and_holds=narrow,
                        disagree=" ".join(r["list_id"] for r in sel if r["stated_in_range"] == "no")))
    write_tsv(os.path.join(ctx.out, "validation.tsv"), val)
    return table


def portal(ctx):
    sets = {}
    for lid in ("scgpt_gene_info", "census_lts_2023-12-15", "census_lts_2025-01-30", "census_lts_2025-11-08",
                "cxg_pin_3.1_hs", "cxg_pin_5.0_hs", "cxg_pin_7.0_hs"):
        try:
            sets[lid] = {t["token"] for t in ctx.tokens(lid) if t["kind"] == "gene_id"}
        except FileNotFoundError:
            pass
    rows = []
    names = list(sets)
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            A_, B_ = sets[a], sets[b]
            rows.append(dict(a=a, b=b, n_a=len(A_), n_b=len(B_), shared=len(A_ & B_), only_a=len(A_ - B_),
                             only_b=len(B_ - A_)))
    write_tsv(os.path.join(ctx.out, "portal_releases.tsv"), rows)
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--truth", required=True)
    ap.add_argument("--skip-coverage", action="store_true")
    ap.add_argument("--label", required=True, help="IDTrack's version whose answers are scored (e.g. 0.1.3)")
    a = ap.parse_args(argv)
    ctx = Ctx(a.data, a.truth, a.label)
    portal(ctx)
    fate_rows, pairs = fates(ctx)
    table_and_cards(ctx, fate_rows, pairs)
    if not a.skip_coverage:
        coverage(ctx)
    print("scores in", ctx.out)


if __name__ == "__main__":
    main()
