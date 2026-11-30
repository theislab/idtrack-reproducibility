"""The scoring of the sequence experiment for one organism: the instrument's own error (controls), Ensembl's recorded
links, IDTrack's answers (recorded and inferred links, unresolved ids, ties), the benchmark's undetermined lines,
and the place instrument beside the sequence, from the stored products (`pipeline.py`) and IDTrack's answers
(`answers.py`). Writes `products/<organism>/scores/`:

- `controls.tsv`: per release of the controls and biotype group: how the instrument judges a control's own gene at
  the target (positive) and its nearest neighbour and a random gene of its group (negative); sensitivity and
  specificity of the call "right" (`same` or `part`) and of the strict call (`same`), among the judged controls (the
  abstentions and the multi-copy genes whose own gene is one of equal copies are counted apart).
- `links.tsv` (one row per recorded link) and `links_summary.tsv` (by assembly change, Ensembl's score bin and
  multi-copy genes apart: the verdicts, the identical-transcript tier, place's verdict, and the rate corrected for
  the instrument's error by the controls of the same biotype group, Rogan and Gladen).
- `links_by_old_gene.tsv`: per old gene of the links, whether its recorded successors include the gene its
  sequence names (the best verdict among them), by the number of successors; and, for several successors,
  whether the one Ensembl scores highest is that gene (`top_named`, `top_not_named`, `tied_top`).
- `answers.tsv` (one row per retired id and mode) and `answers_summary.tsv`: IDTrack's best answers at the target
  judged by sequence, by route (`recorded`: Ensembl's history alone; `inferred`: a path with a bridge; `none`),
  Ensembl's history alone (IDTrack without bridges) and the benchmark's own walk of the history table
  (`harness.make_queries.Truth`, broad), and the instrument's class of the ids no route answers.
- `undetermined.tsv`: the benchmark's undetermined answers of the released tree (the harness's lines in the modest
  run of `r2`, whose answers the release gives) for the scope's ids asked to the target, judged by sequence.
- `place_vs_sequence.tsv`: the two instruments' answers for every retired id at the target, side by side.
"""
import collections
import glob
import gzip
import json
import os

from idtrack_reproducibility import config as CFG
from idtrack_reproducibility.experiments.sequence import instrument as I
from idtrack_reproducibility.experiments.sequence import pipeline as P
from idtrack_reproducibility.experiments.sequence import place as PL
from idtrack_reproducibility.experiments.sequence import units as U
from idtrack_reproducibility.harness import harness_lib as H

BINS = [(0.0, 0.5), (0.5, 0.75), (0.75, 0.9), (0.9, 0.99), (0.99, 1.0001)]
VERDICTS = ["same", "part", "copy", "touch", "elsewhere", "no_gene", "unaligned", "no_sequence"]
JUDGED = VERDICTS[:6]  # the verdicts of a pair the instrument judged (it abstains on the last two)
RIGHT = ("same", "part")
ORDER = VERDICTS + ["not_evaluated"]  # from the strongest agreement to abstention
RELEASED_TREE = "r2"  # the modest run whose answers the release gives (README, "Trees")


def score_bin(s):
    if s in ("", None):
        return "unscored"
    s = float(s)
    for lo, hi in BINS:
        if lo <= s < hi:
            return f"[{lo:g},{min(hi, 1):g}{']' if hi > 1 else ')'}"
    return "unscored"


def score_decile(s):
    """Ensembl's score by tenths; 0 is `unmeasured` (Ensembl writes 0 where it measured nothing)."""
    if s in ("", None):
        return "unscored"
    s = float(s)
    if s == 0:
        return "unmeasured"
    return f"{min(int(s * 10), 9) / 10:.1f}"


def base(g):
    return g.split(".")[0] if g else g


class Products:
    """The stored products of one organism, with the target models needed to judge pairs."""

    def __init__(self, org):
        self.org = org
        d = P.products(org)
        self.th, self.sha = I.thresholds()
        self.seq = {(r["gene_id"], int(r["release"]), int(r["target"])): r
                    for r in H.read_tsv(os.path.join(d, "sequence.tsv.gz"))}
        self.place = {(r["gene_id"], int(r["release"]), int(r["target"])): r
                      for r in H.read_tsv(os.path.join(d, "place.tsv.gz"))}
        self.models = {}
        self.asm = H.gtf_assemblies(org)

    def model(self, T):
        if T not in self.models:
            self.models[T] = PL.models(self.org, T)
        return self.models[T]

    def ev(self, g, L, T):
        """The instrument's answer as `instrument.gene_evidence` gives it, from the stored row (or None)."""
        r = self.seq.get((g, L, T))
        if r is None:
            return None
        hits = {}
        for x in r["hits"].split(";") if r["hits"] else []:
            k, v = x.rsplit(":", 1)
            hits[k] = int(v)
        m = self.model(T)
        return dict(cls=r["class"], named=r["named"].split(";") if r["named"] else [], hits=hits,
                    aligned_bases=int(r["aligned_bases"] or 0),
                    gene_bases={k: m.genes[k]["bases"] for k in hits if k in m.genes},
                    multicopy=r["multicopy"] == "1", identical=set(r["identical_genes"].split(";")) - {""},
                    copy_genes=set(r["copy_genes"].split(";")) - {""},
                    group=r["group"], biotype=r["gene_biotype"])

    def judge(self, g, L, T, other):
        ev = self.ev(g, L, T)
        return I.judge_pair(ev, base(other), self.th) if ev else "not_evaluated"

    def place_verdict(self, g, L, T, other):
        r = self.place.get((g, L, T))
        if r is None:
            return "not_evaluated"
        o = base(other)
        if o in (r["place_named"].split(";") if r["place_named"] else []):
            return "same"
        hits = {x.rsplit(":", 1)[0] for x in r["place_hits"].split(";")} if r["place_hits"] else set()
        if o in hits:
            return "touch"
        if r["place_class"] in ("unmapped", "not_at_source", "patch_at_source"):
            return "not_judged"
        return "no_gene" if r["place_class"] == "none" else "elsewhere"


def _write(path, columns, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fo:
        fo.write("\t".join(columns) + "\n")
        for r in rows:
            fo.write("\t".join(str(r.get(c, "")) for c in columns) + "\n")


def rate(k, n):
    return round(k / n, 4) if n else ""


NEGATIVES = ("neighbour", "tandem", "antisense", "paralog", "random")
HARD = ("neighbour", "tandem", "antisense", "paralog")  # the negatives the correction's specificity is taken from


def controls(pr, org):
    """The instrument's error from the controls (both folds: no answer of IDTrack is involved)."""
    par = {}
    pp = os.path.join(P.products(org), "paralogs.tsv.gz")
    if os.path.exists(pp):
        par = {r["gene_id"]: r["paralog"] for r in H.read_tsv(pp)}
    agg = collections.defaultdict(collections.Counter)
    for c in H.read_tsv(os.path.join(P.products(org), "controls.tsv.gz")):
        g, L, T = c["gene_id"], int(c["release"]), int(c["target"])
        c = dict(c, paralog=par.get(g, ""))
        for key in ((L, c["group"]), (L, "all")):
            own = pr.judge(g, L, T, g)
            agg[key]["n"] += 1
            agg[key][f"pos_{own}"] += 1
            for kind in NEGATIVES:
                if c.get(kind):
                    v = pr.judge(g, L, T, c[kind])
                    agg[key][f"{kind}_n"] += 1
                    agg[key][f"{kind}_{v}"] += 1
                    if kind in HARD:
                        agg[key]["hard_n"] += 1
                        agg[key][f"hard_{v}"] += 1
    out = {}
    for (L, grp), a in sorted(agg.items()):
        judged = a["n"] - a["pos_unaligned"] - a["pos_no_sequence"] - a["pos_copy"]  # copies cannot be told apart
        row = dict(release=L, assembly=pr.asm[L], group=grp, n=a["n"], abstain=a["pos_unaligned"] + a["pos_no_sequence"],
                   copies=a["pos_copy"], judged=judged, **{f"pos_{v}": a[f"pos_{v}"] for v in JUDGED},
                   sens_right=rate(a["pos_same"] + a["pos_part"], judged), sens_same=rate(a["pos_same"], judged))
        for kind in NEGATIVES + ("hard",):
            nj = a[f"{kind}_n"] - a[f"{kind}_unaligned"] - a[f"{kind}_no_sequence"]
            row.update({f"{kind}_judged": nj, f"{kind}_same": a[f"{kind}_same"], f"{kind}_part": a[f"{kind}_part"],
                        f"{kind}_copy": a[f"{kind}_copy"],
                        f"{kind}_spec_right": rate(nj - a[f"{kind}_same"] - a[f"{kind}_part"], nj),
                        f"{kind}_spec_same": rate(nj - a[f"{kind}_same"], nj)})
        out[(L, grp)] = row
    cols = list(next(iter(out.values())).keys()) if out else ["release"]
    _write(os.path.join(P.products(org), "scores", "controls.tsv"), cols, out.values())
    return out


def rogan_gladen(p, se, sp):
    """The rate corrected for an instrument's sensitivity and specificity, clipped to [0, 1]."""
    if p == "" or se is None or sp is None or se + sp - 1 <= 0:
        return ""
    return round(min(1.0, max(0.0, (p + sp - 1) / (se + sp - 1))), 4)


def control_for(ctl, assembly, grp):
    """(sensitivity, specificity) of the call "right" (`same` or `part`) for pairs whose old gene lies on `assembly`:
    from the controls drawn at a release of that assembly (a change of assembly is measured by controls that cross
    it), of the same biotype group (of all groups where that one has none), the specificity against the hard
    negatives pooled (nearest neighbour, tandem neighbour, antisense gene, nearest paralogue); (None, None) without
    controls."""
    rows = [r for (cl, g), r in ctl.items() if r["assembly"] == assembly and g == grp and r["judged"]]
    if not rows:
        rows = [r for (cl, g), r in ctl.items() if r["assembly"] == assembly and g == "all" and r["judged"]]
    if not rows:
        return None, None
    n = sum(r["judged"] for r in rows)
    se = sum((r["pos_same"] + r["pos_part"]) for r in rows) / n
    nj = sum(r["hard_judged"] for r in rows)
    sp = 1 - sum(r["hard_same"] + r["hard_part"] for r in rows) / nj if nj else None
    return se, sp


def links(pr, org, ctl):
    rows = []
    for k in H.read_tsv(os.path.join(P.products(org), "links.tsv.gz")):
        x, y, L, T = k["x"], k["y"], int(k["L"]), int(k["T"])
        ev = pr.ev(x, L, T)
        v = I.judge_pair(ev, y, pr.th) if ev else "not_evaluated"
        rows.append(dict(x=x, y=y, L=L, T=T, session=k["session"], score=k["score"], bin=score_bin(k["score"]),
                         decile=score_decile(k["score"]),
                         change="across" if pr.asm[L] != pr.asm[T] else "within", lineage=k["lineage"],
                         fold=k.get("fold") or U.fold(k["lineage"]),
                         x_class=ev["cls"] if ev else "", x_named=";".join(ev["named"]) if ev else "",
                         x_region=pr.seq[(x, L, T)]["region"] if ev else "",
                         multicopy=int(ev["multicopy"]) if ev else "", group=ev["group"] if ev else "",
                         verdict=v, identical=int(bool(ev and y in ev["identical"])),
                         place=pr.place_verdict(x, L, T, y)))
    cols = ["x", "y", "L", "T", "session", "score", "bin", "decile", "change", "lineage", "fold", "group", "x_region",
            "x_class",
            "x_named",
            "multicopy", "verdict", "identical", "place"]
    _write(os.path.join(P.products(org), "scores", "links.tsv"), cols, rows)
    summary = collections.defaultdict(collections.Counter)
    for r in rows:
        era = pr.asm[r["L"]]
        for key in ((r["change"], r["bin"], r["multicopy"]), (r["change"], "all", r["multicopy"]),
                    (r["change"], "all", "all"), ("all", "all", "all"), (r["change"], "decile " + r["decile"], "all")):
            s = summary[key]
            s["n"] += 1
            s[r["verdict"]] += 1
            s["identical"] += r["identical"]
            s[f"place_{r['place']}"] += 1
            s["lineage\t" + r["lineage"]] = 1
            if r["verdict"] in JUDGED and r["verdict"] != "copy":
                s[f"judged\t{era}\t{r['group']}"] += 1
                s[f"right\t{era}\t{r['group']}"] += r["verdict"] in RIGHT
    out = []
    for (change, b, mc), s in sorted(summary.items(), key=lambda kv: tuple(map(str, kv[0]))):
        judged = sum(s[v] for v in JUDGED) - s["copy"]  # a link to an equal copy is reported, not judged
        right = s["same"] + s["part"]
        corr_num, corr_den = 0.0, 0
        for k in [k for k in s if k.startswith("judged\t")]:
            _, era, grp = k.split("\t")
            n = s[k]
            se, sp = control_for(ctl, era, grp)
            c = rogan_gladen(s[f"right\t{era}\t{grp}"] / n, se, sp)
            if c == "":
                corr_den = None
                break
            corr_num += c * n
            corr_den += n
        out.append(dict(change=change, bin=b, multicopy=mc, links=s["n"],
                        lineages=sum(1 for k in s if k.startswith("lineage\t")), judged=judged,
                        **{v: s[v] for v in VERDICTS}, not_evaluated=s["not_evaluated"],
                        right=rate(right, judged), strict=rate(s["same"], judged),
                        identical=rate(s["identical"], s["n"]),
                        corrected=round(corr_num / corr_den, 4) if corr_den else "",
                        place_same=s["place_same"], place_touch=s["place_touch"], place_elsewhere=s["place_elsewhere"],
                        place_no_gene=s["place_no_gene"], place_not_judged=s["place_not_judged"]))
    _write(os.path.join(P.products(org), "scores", "links_summary.tsv"), list(out[0].keys()) if out else ["change"], out)
    # per old gene: do its recorded successors (at the session's other side) include the gene by sequence?
    by_x = collections.defaultdict(list)
    for r in rows:
        by_x[(r["x"], r["L"], r["T"], r["change"])].append(r)
    xs = collections.Counter()
    for (x, L, T, change), rr in by_x.items():
        n = len(rr)
        size = "1" if n == 1 else ("2-5" if n <= 5 else ">5")
        named = rr[0]["x_class"] in I.NAMED
        best = min((r["verdict"] for r in rr), key=ORDER.index)
        # of several successors, is the one Ensembl scores highest the gene the sequence names?
        top = ""
        if n > 1 and named:
            hi = max(float(r["score"] or 0) for r in rr)
            tops = [r for r in rr if float(r["score"] or 0) == hi]
            top = "tied_top" if len(tops) > 1 else ("top_named" if tops[0]["verdict"] == "same" else "top_not_named")
        for key in ((change, size), (change, "all"), ("all", "all")):
            xs[key + (rr[0]["x_class"] if not named else "named", best, top)] += 1
    xout = [dict(change=k[0], successors=k[1], x_class=k[2], best_verdict=k[3], top_scored=k[4], old_genes=v)
            for k, v in sorted(xs.items(), key=lambda kv: tuple(map(str, kv[0])))]
    _write(os.path.join(P.products(org), "scores", "links_by_old_gene.tsv"),
           ["change", "successors", "x_class", "best_verdict", "top_scored", "old_genes"], xout)
    return rows, out


def read_answers(org):
    p = os.path.join(P.products(org), "answers.jsonl.gz")
    out = {}
    if not os.path.exists(p):
        return out
    with gzip.open(p, "rt") as fh:
        for line in fh:
            a = json.loads(line)
            out[(a["gene_id"], a["release"], a["bridges_allowed"])] = a
    return out


def verdict_of_set(pr, g, L, T, genes):
    """(the best verdict among the answered genes, every gene's verdict); `no_answer` for none."""
    if not genes:
        return "no_answer", []
    vs = [pr.judge(g, L, T, x) for x in genes]
    return min(vs, key=ORDER.index), vs


def symbols(org, rel):
    """{gene: name} and {name: genes} of a release's GTF gene table."""
    g = H.gtf_genes(org, rel) or {}
    by = collections.defaultdict(set)
    for k, r in g.items():
        if r.get("gene_name"):
            by[r["gene_name"]].add(k)
    return {k: r.get("gene_name", "") for k, r in g.items()}, by


def answers(pr, org, units):
    """One row per retired id at the target with every route's answer, judged by one rule: the best verdict among the
    answered genes (`verdict_of_set`) against the instrument's answer (one gene named, several, none, or abstention);
    an answer of several genes keeps its count beside the verdict.

    Routes: IDTrack (`idtrack`: bridges allowed; its route `recorded` or `inferred`), IDTrack with Ensembl's history
    alone (`history`), the benchmark's own walk of the gene-level history table (`walk`, the release-aware baseline:
    the id read at its own release and the record walked to the target), the record's second tier (`tier2`: the
    genes the transcript- and translation-level events carry the id's transcripts and translations to at the next
    release, walked at the gene level to the target), and the recipe by symbol (`symbol`: the genes of the target
    whose name is the old gene's name at its last release, exactly; the gene id itself is no gene of the target)."""
    A = read_answers(org)
    T = P.TARGET
    tier2 = U.SecondTier(org, units.T)
    names_at, sym_cache = {}, {}
    _, by_name_t = symbols(org, T)
    bt_t = {k: r["gene_biotype"] for k, r in (H.gtf_genes(org, T) or {}).items()}
    rows = []
    for (g, L, Tt), r in sorted(pr.seq.items()):
        if Tt != T or "retired" not in r["roles"].split(";"):
            continue
        ev = pr.ev(g, L, T)
        if L not in names_at:
            names_at[L] = symbols(org, L)[0]
        walk = sorted(units.T.walk_fwd(g, L, T, strict=False))
        nxt, t2 = tier2.successors(g, L)
        t2_at = sorted(set().union(*(units.T.walk_fwd(y, nxt, T, strict=False) for y in t2)) if t2 else set())
        name = names_at[L].get(g, "")
        sym = sorted(by_name_t.get(name, set())) if name else []
        row = dict(gene_id=g, release=L, lineage=r["lineage"], fold=r["fold"],
                   change="across" if pr.asm[L] != pr.asm[T] else "within", region=r["region"],
                   group=r["group"], gene_biotype=r["gene_biotype"], seq_class=ev["cls"], seq_named=";".join(ev["named"]),
                   seq_named_biotype=";".join(bt_t.get(x, "") for x in ev["named"]),
                   multicopy=int(ev["multicopy"]), identical=";".join(sorted(ev["identical"])), name=name)
        for route, genes in (("walk", walk), ("tier2", t2_at), ("symbol", sym)):
            v, _ = verdict_of_set(pr, g, L, T, genes)
            row.update({route: ";".join(genes), f"{route}_n": len(genes), f"{route}_verdict": v})
        row["tier2_next"] = ";".join(sorted(t2))
        row["record"] = "gene" if walk else ("transcript_or_translation" if t2_at else "none")
        for mode, key in (("idtrack", True), ("history", False)):
            a = A.get((g, L, key))
            if a is None:
                row[f"{mode}_status"] = "not_asked"
                continue
            best = [c for c in a.get("candidates", []) if c["best"]]
            genes = sorted({base(c["gene"]) for c in best})
            route = "none" if not best else ("inferred" if any(c["bridges"] for c in best) else "recorded")
            v, vs = verdict_of_set(pr, g, L, T, genes)
            row.update({f"{mode}_status": a.get("status", "error"), f"{mode}_route": route,
                        f"{mode}_best": ";".join(genes), f"{mode}_n": len(genes), f"{mode}_tie": int(bool(a.get("tie"))),
                        f"{mode}_verdict": v, f"{mode}_verdicts": ";".join(vs),
                        f"{mode}_score": ";".join(str(round(c["score"], 4)) for c in best),
                        f"{mode}_place": ";".join(pr.place_verdict(g, L, T, x) for x in genes)})
        rows.append(row)
    cols = ["gene_id", "release", "lineage", "fold", "change", "region", "group", "gene_biotype", "seq_class",
            "seq_named", "seq_named_biotype", "multicopy", "identical", "name", "record", "walk", "walk_n",
            "walk_verdict", "tier2_next", "tier2", "tier2_n", "tier2_verdict", "symbol", "symbol_n", "symbol_verdict"] + [
        f"{m}_{f}" for m in ("idtrack", "history") for f in
        ("status", "route", "best", "n", "tie", "verdict", "verdicts", "score", "place")]
    _write(os.path.join(P.products(org), "scores", "answers.tsv"), cols, rows)
    summ = collections.Counter()
    for r in rows:
        for scope in ("all", r["change"] + "|" + r["region"]):
            for mode in ("idtrack", "history", "walk", "tier2", "symbol"):
                n = r.get(f"{mode}_n", 0)
                route = r.get(f"{mode}_route") or (mode if n else "none")
                summ[(r["fold"], scope, mode, route, r["record"], "1" if n == 1 else (">1" if n else "0"),
                      r.get(f"{mode}_verdict", ""), r["seq_class"])] += 1
    out = [dict(fold=k[0], scope=k[1], answer_of=k[2], route=k[3], record=k[4], genes=k[5], verdict=k[6],
                seq_class=k[7], n=v) for k, v in sorted(summ.items(), key=lambda kv: tuple(map(str, kv[0])))]
    _write(os.path.join(P.products(org), "scores", "answers_summary.tsv"),
           ["fold", "scope", "answer_of", "route", "record", "genes", "verdict", "seq_class", "n"], out)
    return rows


def undetermined(pr, org):
    """The harness's undetermined answers of the released tree for the scope's retired ids asked to the target."""
    import pandas as pd

    files = sorted(glob.glob(os.path.join(CFG.get().modest, RELEASED_TREE, org, "harness", "outcomes", "*.parquet")))
    if not files:
        return []
    ids = {}
    for (g, L, T), r in pr.seq.items():
        if T == P.TARGET and "retired" in r["roles"].split(";"):
            ids[g] = L
    rows = []
    for f in files:
        df = pd.read_parquet(f, columns=["qid", "kind", "outcome", "reason", "got", "query", "view"])
        df = df[df["outcome"] == "undetermined"]
        for qid, kind, reason, got, query, view in zip(df["qid"], df["kind"], df["reason"], df["got"], df["query"], df["view"]):
            q = json.loads(query)
            g = base(q.get("id", ""))
            if g not in ids or q.get("to_release") != P.TARGET:
                continue
            L = ids[g]
            genes = sorted({base(x) for x in (got or "").split(";") if x})
            v, vs = verdict_of_set(pr, g, L, P.TARGET, genes)
            rows.append(dict(qid=qid, kind=kind, view=view, gene_id=g, fold=pr.seq[(g, L, P.TARGET)]["fold"],
                             region=pr.seq[(g, L, P.TARGET)]["region"], from_release=q.get("from_release"), last_release=L,
                             got=";".join(genes), verdict=v, verdicts=";".join(vs), seq_class=pr.seq[(g, L, P.TARGET)]["class"],
                             reason=reason))
    _write(os.path.join(P.products(org), "scores", "undetermined.tsv"),
           ["qid", "kind", "view", "gene_id", "fold", "region", "from_release", "last_release", "got", "verdict",
            "verdicts", "seq_class", "reason"], rows)
    return rows


def place_vs_sequence(pr, org):
    rows = []
    for (g, L, T), r in sorted(pr.seq.items()):
        if T != P.TARGET or "retired" not in r["roles"].split(";"):
            continue
        p = pr.place[(g, L, T)]
        sn = set(r["named"].split(";")) - {""}
        pn = set(p["place_named"].split(";")) - {""}
        if sn and pn:
            rel = "agree" if sn == pn else "disagree"
        elif not sn and not pn:
            rel = "both_none" if (r["class"] == "none" and p["place_class"] == "none") else "neither_names"
        else:
            rel = "sequence_only" if sn else "place_only"
        rows.append(dict(gene_id=g, release=L, fold=r["fold"], region=r["region"], group=r["group"], seq_class=r["class"],
                         seq_named=r["named"], place_class=p["place_class"], place_named=p["place_named"],
                         relation=rel, seq_hits=r["hits"], place_hits=p["place_hits"]))
    _write(os.path.join(P.products(org), "scores", "place_vs_sequence.tsv"),
           ["gene_id", "release", "fold", "region", "group", "seq_class", "seq_named", "place_class", "place_named",
            "relation", "seq_hits", "place_hits"], rows)
    return rows


def boot(rows, cluster, hit, seed=20261130, reps=1000):
    """(k, n, rate, lower, upper): the share of `rows` for which `hit(row)` holds, with a 95 % interval from a bootstrap
    over the clusters (`cluster(row)`: the lineage)."""
    import random

    n, k = len(rows), sum(1 for r in rows if hit(r))
    if not n:
        return 0, 0, "", "", ""
    by = collections.defaultdict(lambda: [0, 0])
    for r in rows:
        c = by[cluster(r)]
        c[0] += 1
        c[1] += bool(hit(r))
    cl = list(by.values())
    rng = random.Random(seed)
    est = []
    for _ in range(reps):
        nn = kk = 0
        for _ in range(len(cl)):
            a, b = cl[rng.randrange(len(cl))]
            nn += a
            kk += b
        est.append(kk / nn if nn else 0.0)
    est.sort()
    return k, n, round(k / n, 4), round(est[int(0.025 * reps)], 4), round(est[int(0.975 * reps) - 1], 4)


def headlines(org, link_rows, answer_rows):
    """The pilot's headline numbers with intervals over lineages (`headlines.tsv`). Ensembl's record and the
    instrument: both folds; IDTrack: the open fold only. Primary assembly unless the row says otherwise."""
    out = []

    def add(name, scope, rows, hit, cluster, note=""):
        k, n, r, lo, hi = boot(rows, cluster, hit)
        out.append(dict(name=name, scope=scope, k=k, n=n, rate=r, lower=lo, upper=hi,
                        clusters=len({cluster(x) for x in rows}), note=note))

    judged = lambda r, f="verdict": r[f] in JUDGED and r[f] != "copy"  # noqa: E731
    right = lambda f: (lambda r: r[f] in RIGHT)  # noqa: E731
    same = lambda f: (lambda r: r[f] == "same")  # noqa: E731
    lin = lambda r: r["lineage"]  # noqa: E731
    for change in ("within", "across"):
        rows = [r for r in link_rows if r["change"] == change and r["x_region"] == "primary"]
        single = [r for r in rows if r["multicopy"] == 0 and judged(r)]
        add("recorded_links_right", change, single, right("verdict"), lin, "links, multi-copy old genes apart")
        add("recorded_links_strict", change, single, same("verdict"), lin)
        mc = [r for r in rows if r["multicopy"] == 1]
        add("recorded_links_multicopy_copy_or_right", change, mc, lambda r: r["verdict"] in RIGHT + ("copy",), lin)
        by_x = collections.defaultdict(list)
        for r in rows:
            by_x[(r["x"], r["L"])].append(r)
        xs = [dict(lineage=v[0]["lineage"], hit=any(r["verdict"] == "same" for r in v)) for v in by_x.values()
              if v[0]["x_class"] in I.NAMED]
        add("old_genes_successors_include_named", change, xs, lambda r: r["hit"], lin,
            "old genes whose sequence names one gene")
    prim = [r for r in answer_rows if r["region"] == "primary"]
    for change in ("within", "across", "all"):
        rows = [r for r in prim if change == "all" or r["change"] == change]
        none = [r for r in rows if r["record"] == "none"]
        add("no_recorded_successor_one_gene_by_sequence", change, none, lambda r: r["seq_class"] in I.NAMED, lin,
            "after the gene, transcript and translation records")
        add("no_recorded_successor_aligned_no_gene", change, none, lambda r: r["seq_class"] == "none", lin)
        add("gene_record_none_but_second_tier", change, [r for r in rows if not r["walk_n"]],
            lambda r: r["record"] == "transcript_or_translation", lin)
        op = [r for r in rows if r["fold"] == "open"]
        label = "not independent of place" if change == "within" else ("independent of place" if change == "across"
                                                                         else "")
        inf = [r for r in op if r.get("idtrack_route") == "inferred" and judged(r, "idtrack_verdict")]
        add("idtrack_inferred_right", change, inf, right("idtrack_verdict"), lin, "open fold; " + label)
        add("idtrack_inferred_strict", change, inf, same("idtrack_verdict"), lin, "open fold; " + label)
        rec = [r for r in op if r.get("idtrack_route") == "recorded" and judged(r, "idtrack_verdict")]
        add("idtrack_recorded_right", change, rec, right("idtrack_verdict"), lin, "open fold")
        one = [r for r in op if r["record"] == "none" and r["seq_class"] in I.NAMED]
        add("idtrack_reaches_gene_where_record_ends", change, one, lambda r: r.get("idtrack_verdict") == "same", lin,
            "open fold; the gain of inferred links over the three-tier record")
        add("idtrack_other_gene_where_record_ends", change, one,
            lambda r: r.get("idtrack_verdict") in ("touch", "elsewhere", "no_gene"), lin, "open fold")
        for route in ("walk", "tier2", "symbol", "history"):
            f = f"{route}_verdict"
            rr = [r for r in op if r.get(f, "no_answer") != "no_answer" and judged(r, f)]
            add(f"{route}_answered_right", change, rr, right(f), lin, "open fold")
        tie = [r for r in op if r.get("idtrack_tie") == 1 and judged(r, "idtrack_verdict")]
        add("idtrack_ties_include_gene", change, tie, right("idtrack_verdict"), lin, "open fold")
    _write(os.path.join(P.products(org), "scores", "headlines.tsv"),
           ["name", "scope", "k", "n", "rate", "lower", "upper", "clusters", "note"], out)
    return out


def run(org):
    pr = Products(org)
    units = U.Units(org, P.TARGET)
    ctl = controls(pr, org)
    link_rows, _ = links(pr, org, ctl)
    answer_rows = answers(pr, org, units)
    headlines(org, link_rows, answer_rows)
    undetermined(pr, org)
    place_vs_sequence(pr, org)
    print(f"{org}: scores written to {os.path.join(P.products(org), 'scores')}", flush=True)
