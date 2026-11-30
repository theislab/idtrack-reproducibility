"""The scoring of the sequence experiment for one organism: the instrument's own error (controls), Ensembl's recorded
links, IDTrack's answers (recorded and inferred links, unresolved ids, ties), the benchmark's undetermined lines,
and the place instrument beside the sequence, from the stored products (`pipeline.py`) and IDTrack's answers
(`answers.py`). Writes `products/<organism>/scores/`:

- `controls.tsv`: per release of the controls and biotype group: how the instrument judges a control's own gene at
  the target (positive) and its nearest neighbour and a random gene of its group (negative); sensitivity and
  specificity of the call "right" (`same` or `part`) and of the strict call (`same`).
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
VERDICTS = ["same", "part", "touch", "elsewhere", "no_gene", "unaligned", "no_sequence"]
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


def controls(pr, org):
    rows = []
    agg = collections.defaultdict(collections.Counter)
    for c in H.read_tsv(os.path.join(P.products(org), "controls.tsv.gz")):
        g, L, T = c["gene_id"], int(c["release"]), int(c["target"])
        key = (L, c["group"])
        own = pr.judge(g, L, T, g)
        agg[key]["n"] += 1
        agg[key][f"pos_{own}"] += 1
        for kind in ("neighbour", "random"):
            if c[kind]:
                v = pr.judge(g, L, T, c[kind])
                agg[key][f"{kind}_n"] += 1
                agg[key][f"{kind}_{v}"] += 1
    out = {}
    for (L, grp), a in sorted(agg.items()):
        judged = a["n"] - a["pos_unaligned"] - a["pos_no_sequence"]
        nj = a["neighbour_n"] - a["neighbour_unaligned"] - a["neighbour_no_sequence"]
        rj = a["random_n"] - a["random_unaligned"] - a["random_no_sequence"]
        row = dict(release=L, assembly=pr.asm[L], group=grp, n=a["n"], abstain=a["pos_unaligned"] + a["pos_no_sequence"], judged=judged,
                   **{f"pos_{v}": a[f"pos_{v}"] for v in VERDICTS[:5]},
                   sens_right=rate(a["pos_same"] + a["pos_part"], judged), sens_same=rate(a["pos_same"], judged),
                   neighbour_judged=nj, neighbour_same=a["neighbour_same"], neighbour_part=a["neighbour_part"],
                   neighbour_touch=a["neighbour_touch"],
                   spec_right_neighbour=rate(nj - a["neighbour_same"] - a["neighbour_part"], nj),
                   random_judged=rj, random_same=a["random_same"], random_part=a["random_part"],
                   spec_right_random=rate(rj - a["random_same"] - a["random_part"], rj))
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
    it), of the same biotype group (of all groups where that one has none); (None, None) without controls."""
    rows = [r for (cl, g), r in ctl.items() if r["assembly"] == assembly and g == grp and r["judged"]]
    if not rows:  # a group without judged controls: the controls of every group of the assembly
        rows = [r for (cl, g), r in ctl.items() if r["assembly"] == assembly and r["judged"]]
    if not rows:
        return None, None
    n = sum(r["judged"] for r in rows)
    se = sum((r["pos_same"] + r["pos_part"]) for r in rows) / n
    nj = sum(r["neighbour_judged"] for r in rows)
    sp = 1 - sum(r["neighbour_same"] + r["neighbour_part"] for r in rows) / nj if nj else None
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
                         x_class=ev["cls"] if ev else "", x_named=";".join(ev["named"]) if ev else "",
                         multicopy=int(ev["multicopy"]) if ev else "", group=ev["group"] if ev else "",
                         verdict=v, identical=int(bool(ev and y in ev["identical"])),
                         place=pr.place_verdict(x, L, T, y)))
    cols = ["x", "y", "L", "T", "session", "score", "bin", "decile", "change", "lineage", "group", "x_class", "x_named",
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
            if r["verdict"] in VERDICTS[:5]:
                s[f"judged\t{era}\t{r['group']}"] += 1
                s[f"right\t{era}\t{r['group']}"] += r["verdict"] in RIGHT
    out = []
    for (change, b, mc), s in sorted(summary.items(), key=lambda kv: tuple(map(str, kv[0]))):
        judged = sum(s[v] for v in VERDICTS[:5])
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


def answers(pr, org, units):
    A = read_answers(org)
    T = P.TARGET
    rows = []
    for (g, L, Tt), r in sorted(pr.seq.items()):
        if Tt != T or "retired" not in r["roles"].split(";"):
            continue
        ev = pr.ev(g, L, T)
        walk = sorted(units.T.walk_fwd(g, L, T, strict=False))
        row = dict(gene_id=g, release=L, change="across" if pr.asm[L] != pr.asm[T] else "within", region=r["region"],
                   group=r["group"], seq_class=ev["cls"], seq_named=";".join(ev["named"]),
                   multicopy=int(ev["multicopy"]), identical=";".join(sorted(ev["identical"])),
                   walk=";".join(walk))
        row["walk_verdict"], _ = verdict_of_set(pr, g, L, T, walk)
        row["walk_n"] = len(walk)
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
    cols = ["gene_id", "release", "change", "region", "group", "seq_class", "seq_named", "multicopy", "identical",
            "walk", "walk_n", "walk_verdict"] + [f"{m}_{f}" for m in ("idtrack", "history") for f in
                                                 ("status", "route", "best", "n", "tie", "verdict", "verdicts",
                                                  "score", "place")]
    _write(os.path.join(P.products(org), "scores", "answers.tsv"), cols, rows)
    summ = collections.Counter()
    for r in rows:
        for scope in ("all", r["change"] + "|" + r["region"]):
            for mode in ("idtrack", "history"):
                n = r.get(f"{mode}_n", 0)
                summ[(scope, mode, r.get(f"{mode}_route", ""), "1" if n == 1 else (">1" if n else "0"),
                      r.get(f"{mode}_verdict", ""), r["seq_class"])] += 1
            n = r["walk_n"]
            summ[(scope, "walk", "walk" if n else "none", "1" if n == 1 else (">1" if n else "0"), r["walk_verdict"],
                  r["seq_class"])] += 1
    out = [dict(scope=k[0], answer_of=k[1], route=k[2], genes=k[3], verdict=k[4], seq_class=k[5], n=v)
           for k, v in sorted(summ.items(), key=lambda kv: tuple(map(str, kv[0])))]
    _write(os.path.join(P.products(org), "scores", "answers_summary.tsv"),
           ["scope", "answer_of", "route", "genes", "verdict", "seq_class", "n"], out)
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
            rows.append(dict(qid=qid, kind=kind, view=view, gene_id=g, from_release=q.get("from_release"), last_release=L,
                             got=";".join(genes), verdict=v, verdicts=";".join(vs), seq_class=pr.seq[(g, L, P.TARGET)]["class"],
                             reason=reason))
    _write(os.path.join(P.products(org), "scores", "undetermined.tsv"),
           ["qid", "kind", "view", "gene_id", "from_release", "last_release", "got", "verdict", "verdicts", "seq_class",
            "reason"], rows)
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
        rows.append(dict(gene_id=g, release=L, region=r["region"], group=r["group"], seq_class=r["class"],
                         seq_named=r["named"], place_class=p["place_class"], place_named=p["place_named"],
                         relation=rel, seq_hits=r["hits"], place_hits=p["place_hits"]))
    _write(os.path.join(P.products(org), "scores", "place_vs_sequence.tsv"),
           ["gene_id", "release", "region", "group", "seq_class", "seq_named", "place_class", "place_named",
            "relation", "seq_hits", "place_hits"], rows)
    return rows


def run(org):
    pr = Products(org)
    units = U.Units(org, P.TARGET)
    ctl = controls(pr, org)
    links(pr, org, ctl)
    answers(pr, org, units)
    undetermined(pr, org)
    place_vs_sequence(pr, org)
    print(f"{org}: scores written to {os.path.join(P.products(org), 'scores')}", flush=True)
