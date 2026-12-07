"""The scoring of the sequence experiment for one organism: the instrument's own error (controls), Ensembl's recorded
links, IDTrack's answers (recorded and inferred links, unresolved ids, ties), the benchmark's undetermined lines,
and the place instrument beside the sequence, from the stored products (`pipeline.py`) and IDTrack's answers
(`answers.py`). Writes `products/<scope>/<organism>/scores_<label>/` (`thresholds_<name>/scores_<label>/` for another
thresholds file), every file below on every run but `undetermined.tsv`, which needs the harness's run:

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
  (`harness.make_queries.Truth`, broad), and the instrument's class of the ids no route answers; the summary counted
  for every half (`stricter.HALVES`).
- `strict_sealed.tsv`: the sealed lineages left out of the stricter row (`stricter.excluded`), with the truths that
  judge one of their gene ids on the open half.
- `headlines.tsv` and `paired.tsv`, each with its sealed twin (`headlines_sealed.tsv`, `paired_sealed.tsv`): the
  rows of IDTrack's answers on the open half beside the rows with no answer of IDTrack, and the rows of IDTrack's
  answers on the halves held out (`stricter.split`).
- `undetermined.tsv`: the benchmark's undetermined answers of the version scored (the accuracy harness's lines asked
  of it by the steps `harness` and `harness_score`, `--harness-run`) for the scope's ids asked to the target, judged by
  sequence.
- `place_vs_sequence.tsv`: the two instruments' answers for every retired id at the target, side by side.
"""
import collections
import glob
import gzip
import json
import os

from idtrack_reproducibility import words as W
from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import stricter as ST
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
REGIONS = ("primary", "patch", "haplotype_or_patch", "par")  # the headline is the primary assembly's; the others apart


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
        d = P.results(org)
        self.th, self.sha = P.thresholds()
        self.seq = {(r["gene_id"], int(r["release"]), int(r["target"])): r
                    for r in H.read_tsv(os.path.join(d, "sequence.tsv.gz"))}
        self.place = {(r["gene_id"], int(r["release"]), int(r["target"])): r
                      for r in H.read_tsv(os.path.join(d, "place.tsv.gz"))}
        self.models = {}
        self.asm = H.gtf_assemblies(org)

    def region(self, g, L):
        """Where the old gene lay at its release: `patch` (the truth's GTF of patches), `haplotype_or_patch` (a
        sequence that Ensembl's assembly exceptions of that release list as a haplotype or a patch: GRCh37's main GTF
        holds the alternative haplotypes' genes), `par` (the pseudoautosomal copy, within a `PAR` exception), else
        `primary` (the reference sequence)."""
        if not hasattr(self, "_genes"):
            self._genes, self._exc = {}, {}
        if L not in self._genes:
            self._genes[L] = H.gtf_genes(self.org, L) or {}
            p = os.path.join(H.truth_dir(self.org), "exceptions", f"{L}.tsv")
            self._exc[L] = H.read_tsv(p) if os.path.exists(p) else []
        row = self._genes[L].get(g)
        if row is None:
            return ""
        if row.get("region") == "patch":
            return "patch"
        seq, start, end = row["seqname"], int(row["start"]), int(row["end"])
        for e in self._exc[L]:
            if e["seqname"] != seq:
                continue
            t = e["type"].upper()
            if t.startswith(("HAP", "PATCH")):
                return "haplotype_or_patch"
            if t == "PAR" and int(e["start"]) <= start and end <= int(e["end"]):
                return "par"
        return "primary"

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


LABEL = {}


def scores_dir(org):
    """The scores of IDTrack's version under scoring (`--label`), beside the instrument's products."""
    return os.path.join(P.results(org), f"scores_{LABEL['label']}")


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
    """The instrument's error from the controls (both folds: no answer of IDTrack is involved), per pair of releases
    (L, T), kind of control and biotype group, with the kinds and the groups pooled (`all`)."""
    par = {}
    pp = os.path.join(P.products(org), "paralogs.tsv.gz")
    if os.path.exists(pp):
        par = {r["gene_id"]: r["paralog"] for r in H.read_tsv(pp)}
    agg = collections.defaultdict(collections.Counter)
    for c in H.read_tsv(os.path.join(P.products(org), "controls.tsv.gz")):
        g, L, T = c["gene_id"], int(c["release"]), int(c["target"])
        kind = c.get("kind") or "unchanged"
        c = dict(c, paralog=par.get(g, "") if T == P.TARGET else "")
        own = pr.judge(g, L, T, g)
        negs = [(k, pr.judge(g, L, T, c[k])) for k in NEGATIVES if c.get(k)]
        for key in ((L, T, kind, c["group"]), (L, T, kind, "all"), (L, T, "all", c["group"]), (L, T, "all", "all")):
            a = agg[key]
            a["n"] += 1
            a[f"pos_{own}"] += 1
            for k, v in negs:
                a[f"{k}_n"] += 1
                a[f"{k}_{v}"] += 1
                if k in HARD:
                    a["hard_n"] += 1
                    a[f"hard_{v}"] += 1
    out = {}
    for (L, T, kind, grp), a in sorted(agg.items(), key=lambda kv: tuple(map(str, kv[0]))):
        judged = a["n"] - a["pos_unaligned"] - a["pos_no_sequence"] - a["pos_copy"]  # copies cannot be told apart
        row = dict(release=L, target=T, assembly=pr.asm[L], target_assembly=pr.asm[T], kind=kind, group=grp, n=a["n"],
                   abstain=a["pos_unaligned"] + a["pos_no_sequence"], copies=a["pos_copy"], judged=judged,
                   **{f"pos_{v}": a[f"pos_{v}"] for v in JUDGED},
                   sens_right=rate(a["pos_same"] + a["pos_part"], judged), sens_same=rate(a["pos_same"], judged))
        for k in NEGATIVES + ("hard",):
            nj = a[f"{k}_n"] - a[f"{k}_unaligned"] - a[f"{k}_no_sequence"]
            row.update({f"{k}_judged": nj, f"{k}_same": a[f"{k}_same"], f"{k}_part": a[f"{k}_part"],
                        f"{k}_copy": a[f"{k}_copy"],
                        f"{k}_spec_right": rate(nj - a[f"{k}_same"] - a[f"{k}_part"], nj),
                        f"{k}_spec_same": rate(nj - a[f"{k}_same"], nj)})
        out[(L, T, kind, grp)] = row
    cols = list(next(iter(out.values())).keys()) if out else ["release"]
    _write(os.path.join(scores_dir(org), "controls.tsv"), cols, out.values())
    return out


def rogan_gladen(p, se, sp):
    """The rate corrected for an instrument's sensitivity and specificity, clipped to [0, 1]."""
    if p == "" or se is None or sp is None or se + sp - 1 <= 0:
        return ""
    return round(min(1.0, max(0.0, (p + sp - 1) / (se + sp - 1))), 4)


def control_for(ctl, assembly, target_assembly, grp, strict=False):
    """(sensitivity, specificity) of the call "right" (`same` or `part`; with `strict`, `same`) for pairs from
    `assembly` to `target_assembly`: from the controls drawn between releases of those assemblies, both kinds pooled,
    of the same biotype group (of all groups where that one has none), the specificity against the hard negatives
    pooled (nearest neighbour, tandem neighbour, antisense gene, nearest paralogue); (None, None) without controls."""
    def pick(g):
        return [r for (L, T, kind, gg), r in ctl.items()
                if kind == "all" and gg == g and r["assembly"] == assembly and r["target_assembly"] == target_assembly
                and r["judged"]]
    rows = pick(grp) or pick("all")
    if not rows:
        return None, None
    n = sum(r["judged"] for r in rows)
    se = sum(r["pos_same"] + (0 if strict else r["pos_part"]) for r in rows) / n
    nj = sum(r["hard_judged"] for r in rows)
    sp = 1 - sum(r["hard_same"] + (0 if strict else r["hard_part"]) for r in rows) / nj if nj else None
    return se, sp


def links(pr, org, ctl):
    rows = []
    raw = H.read_tsv(os.path.join(P.products(org), "links.tsv.gz"))
    n_succ = collections.Counter((k["x"], k["L"], k["T"]) for k in raw)
    for k in raw:
        x, y, L, T = k["x"], k["y"], int(k["L"]), int(k["T"])
        ev = pr.ev(x, L, T)
        v = I.judge_pair(ev, y, pr.th) if ev else "not_evaluated"
        rows.append(dict(x=x, y=y, L=L, T=T, session=k["session"], score=k["score"], bin=score_bin(k["score"]),
                         decile=score_decile(k["score"]),
                         change="across" if pr.asm[L] != pr.asm[T] else "within", lineage=k["lineage"],
                         fold=k.get("fold") or U.fold(k["lineage"]),
                         x_class=ev["cls"] if ev else "", x_named=";".join(ev["named"]) if ev else "",
                         x_region=pr.region(x, L) if ev else "",
                         multicopy=int(ev["multicopy"]) if ev else "", group=ev["group"] if ev else "",
                         verdict=v, identical=int(bool(ev and y in ev["identical"])),
                         place=pr.place_verdict(x, L, T, y), successors=n_succ[(k["x"], k["L"], k["T"])],
                         assembly=pr.asm[L], target_assembly=pr.asm[T]))
    cols = ["x", "y", "L", "T", "session", "score", "bin", "decile", "change", "lineage", "fold", "group", "x_region",
            "x_class",
            "x_named",
            "multicopy", "successors", "assembly", "target_assembly", "verdict", "identical", "place"]
    _write(os.path.join(scores_dir(org), "links.tsv"), cols, rows)
    summary = collections.defaultdict(collections.Counter)
    for r in rows:
        era = pr.asm[r["L"]] + "\t" + pr.asm[r["T"]]
        succ = "one successor" if r["successors"] == 1 else "several successors"
        for key in ((r["change"], r["bin"], r["multicopy"]), (r["change"], "all", r["multicopy"]),
                    (r["change"], "all", "all"), ("all", "all", "all"), (r["change"], "decile " + r["decile"], "all"),
                    (r["change"], f"decile {r['decile']}, {succ}", "all"),
                    (f"{r['assembly']} to {r['target_assembly']}", "decile " + r["decile"], "all"),
                    (f"{r['assembly']} to {r['target_assembly']}", "all", "all")):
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
            _, a1, a2, grp = k.split("\t")
            n = s[k]
            se, sp = control_for(ctl, a1, a2, grp)
            c = rogan_gladen(s[f"right\t{a1}\t{a2}\t{grp}"] / n, se, sp)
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
    _write(os.path.join(scores_dir(org), "links_summary.tsv"), list(out[0].keys()) if out else ["change"], out)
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
    _write(os.path.join(scores_dir(org), "links_by_old_gene.tsv"),
           ["change", "successors", "x_class", "best_verdict", "top_scored", "old_genes"], xout)
    return rows, out


def read_answers(org):
    from idtrack_reproducibility.experiments.sequence import answers as AN
    p = AN.answers_path(org, LABEL["label"])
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


def inferred(c):
    """Whether a stored candidate rests on an inferred link: a bridge on its path, or (IDTrack 0.2.0) its route
    `inferred`, which also covers the gene at the identical place."""
    return bool(c.get("bridges")) or c.get("route") == W.INFERRED_ROUTE


def bridge_via(a):
    """The kind of evidence of an answer's bridges: the databases of the identifiers they went through, sorted and
    joined (a bridge through several identifiers names each database once)."""
    dbs = set()
    for b in a.get("bridges_taken", []):
        for t in b.get("through", []):
            if t:
                dbs.add(str(t[0]))
    return "+".join(sorted(dbs)) or "unknown"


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
                   change="across" if pr.asm[L] != pr.asm[T] else "within", region=pr.region(g, L),
                   group=r["group"], gene_biotype=r["gene_biotype"], seq_class=ev["cls"], seq_named=";".join(ev["named"]),
                   seq_named_biotype=";".join(bt_t.get(x, "") for x in ev["named"]),
                   multicopy=int(ev["multicopy"]), identical=";".join(sorted(ev["identical"])), name=name)
        for route, genes in (("walk", walk), ("tier2", t2_at), ("symbol", sym)):
            v, _ = verdict_of_set(pr, g, L, T, genes)
            row.update({route: ";".join(genes), f"{route}_n": len(genes), f"{route}_verdict": v})
        row["tier2_next"] = ";".join(sorted(t2))
        # the rule on gene models: the gene of the target that the old gene's model overlaps (family D's place)
        pl = pr.place.get((g, L, T))
        pn = sorted(set(pl["place_named"].split(";")) - {""}) if pl else []
        row["place_rule"] = ";".join(pn)
        row["place_rule_n"] = len(pn)
        row["place_rule_verdict"], _ = verdict_of_set(pr, g, L, T, pn)
        row["record"] = "gene" if walk else ("transcript_or_translation" if t2_at else "none")
        for mode, key in (("idtrack", True), ("history", False)):
            a = A.get((g, L, key))
            if a is None:
                row[f"{mode}_status"] = "not_asked"
                continue
            best = [c for c in a.get("candidates", []) if c["best"]]
            genes = sorted({base(c["gene"]) for c in best})
            route = "none" if not best else ("inferred" if any(inferred(c) for c in best) else "recorded")
            v, vs = verdict_of_set(pr, g, L, T, genes)
            row.update({f"{mode}_status": a.get("status", "error"), f"{mode}_route": route,
                        f"{mode}_best": ";".join(genes), f"{mode}_n": len(genes), f"{mode}_tie": int(bool(a.get("tie"))),
                        f"{mode}_verdict": v, f"{mode}_verdicts": ";".join(vs),
                        f"{mode}_place": ";".join(pr.place_verdict(g, L, T, x) for x in genes),
                        f"{mode}_via": bridge_via(a) if route == "inferred" else ""})
        rows.append(row)
    cols = ["gene_id", "release", "lineage", "fold", "change", "region", "group", "gene_biotype", "seq_class",
            "seq_named", "seq_named_biotype", "multicopy", "identical", "name", "record", "walk", "walk_n",
            "walk_verdict", "tier2_next", "tier2", "tier2_n", "tier2_verdict", "symbol", "symbol_n", "symbol_verdict",
            "place_rule", "place_rule_n", "place_rule_verdict"] + [
        f"{m}_{f}" for m in ("idtrack", "history") for f in
        ("status", "route", "best", "n", "tie", "verdict", "verdicts", "place", "via")]
    _write(os.path.join(scores_dir(org), "answers.tsv"), cols, rows)
    return rows


def answers_summary(org, rows, strict_out, last):
    """`answers_summary.tsv`: the lines of every route counted per half (`stricter.halves`), scope (`all`, the change
    of assembly and region, and `last_step`: the ids whose last release is the release just before the target), route,
    record, number of genes, verdict and the instrument's class, with each cell's judged lineages (`units`) and the
    half's units left out as seen and out of the stricter row."""
    summ, units, left = collections.Counter(), collections.defaultdict(set), {}
    for half, rr, gone, strict in ST.halves(rows, "sequence", lambda r: r["lineage"], strict_out):
        left[half] = (gone, strict)
        for r in rr:
            scopes = ("all", r["change"] + "|" + r["region"]) + ((ST.LAST_STEP,) if r["release"] == last else ())
            for scope in scopes:
                for mode in ("idtrack", "history", "walk", "tier2", "symbol", "place_rule"):
                    n = r.get(f"{mode}_n", 0)
                    route = r.get(f"{mode}_route") or (mode if n else "none")
                    key = (half, scope, mode, route, r["record"], "1" if n == 1 else (">1" if n else "0"),
                           r.get(f"{mode}_verdict", ""), r["seq_class"])
                    summ[key] += 1
                    units[key].add(r["lineage"])
    out = [dict(fold=k[0], scope=k[1], answer_of=k[2], route=k[3], record=k[4], genes=k[5], verdict=k[6],
                seq_class=k[7], n=v, units=len(units[k]), left_out=left[k[0]][0], strict_left_out=left[k[0]][1])
           for k, v in sorted(summ.items(), key=lambda kv: tuple(map(str, kv[0])))]
    _write(os.path.join(scores_dir(org), "answers_summary.tsv"),
           ["fold", "scope", "answer_of", "route", "record", "genes", "verdict", "seq_class", "n", "units", "left_out",
            "strict_left_out"], out)
    return out


def strict_out(org, units, rows):
    """{unit: (truths, gene ids)}: the sealed lineages of the retired ids that leave the stricter row
    (`stricter.excluded`), written to `strict_sealed.tsv`."""
    lin = units.lineages()
    ex = ST.excluded(lambda g: lin.get(g, g), {r["lineage"] for r in rows if FO.fold(r["lineage"]) == "sealed"},
                     ST.open_judged(org))
    _write(os.path.join(scores_dir(org), "strict_sealed.tsv"), ST.EXCLUDED_COLS, ST.excluded_rows(org, ex))
    return ex


def write_halves(org, name, columns, rows, **kw):
    """`<name>` and its sealed twin (`stricter.split`): the rows of IDTrack's answers on a half held out go to the
    twin."""
    pub, sealed = ST.split(rows, org, **kw)
    _write(os.path.join(scores_dir(org), name), columns, pub)
    _write(ST.sealed_name(os.path.join(scores_dir(org), name)), columns, sealed)


def answer_genes(got):
    """The unversioned genes of a harness's answer as its outcomes write it (`got`, the genes joined by a comma:
    `families.scorer._row`)."""
    return sorted({base(x.strip()) for x in (got or "").split(",") if x.strip()})


def undetermined(pr, org, run_folder):
    """The harness's undetermined answers of the version scored (`--harness-run`: the scored run folder of the harness
    for this organism) for the scope's retired ids asked to the target."""
    import pandas as pd

    files = sorted(glob.glob(os.path.join(run_folder, "outcomes", "*.parquet")))
    if not files:
        raise SystemExit(f"no scored answers of the harness in {run_folder}/outcomes (the steps harness and "
                         "harness_score write them)")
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
            genes = answer_genes(got)
            v, vs = verdict_of_set(pr, g, L, P.TARGET, genes)
            rows.append(dict(qid=qid, kind=kind, view=view, gene_id=g, fold=pr.seq[(g, L, P.TARGET)]["fold"],
                             region=pr.region(g, L), from_release=q.get("from_release"), last_release=L,
                             got=";".join(genes), verdict=v, verdicts=";".join(vs), seq_class=pr.seq[(g, L, P.TARGET)]["class"],
                             reason=reason))
    _write(os.path.join(scores_dir(org), "undetermined.tsv"),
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
        rows.append(dict(gene_id=g, release=L, fold=r["fold"], region=pr.region(g, L), group=r["group"], seq_class=r["class"],
                         seq_named=r["named"], place_class=p["place_class"], place_named=p["place_named"],
                         relation=rel, seq_hits=r["hits"], place_hits=p["place_hits"]))
    _write(os.path.join(scores_dir(org), "place_vs_sequence.tsv"),
           ["gene_id", "release", "fold", "region", "group", "seq_class", "seq_named", "place_class", "place_named",
            "relation", "seq_hits", "place_hits"], rows)
    return rows


def _resample(n_clusters, seed, reps, chunk=100):
    """Bootstrap draws over clusters: arrays of cluster indices, `chunk` replicates at a time."""
    import numpy as np

    rng = np.random.default_rng(seed)
    for i in range(0, reps, chunk):
        yield rng.integers(0, n_clusters, size=(min(chunk, reps - i), n_clusters))


def boot(rows, cluster, hit, seed=20261130, reps=1000):
    """(k, n, rate, lower, upper): the share of `rows` for which `hit(row)` holds, with a 95 % interval from a bootstrap
    over the clusters (`cluster(row)`: the lineage)."""
    import numpy as np

    n, k = len(rows), sum(1 for r in rows if hit(r))
    if not n:
        return 0, 0, "", "", ""
    by = collections.defaultdict(lambda: [0, 0])
    for r in rows:
        c = by[cluster(r)]
        c[0] += 1
        c[1] += bool(hit(r))
    cl = np.array(list(by.values()), dtype=float)
    est = np.concatenate([cl[ix, 1].sum(axis=1) / cl[ix, 0].sum(axis=1) for ix in _resample(len(cl), seed, reps)])
    lo, hi = np.quantile(est, [0.025, 0.975])
    return k, n, round(k / n, 4), round(float(lo), 4), round(float(hi), 4)


HEADLINE_COLS = ["name", "fold", "scope", "region", "k", "n", "rate", "lower", "upper", "clusters", "left_out",
                 "strict_left_out", "of_idtrack", "note"]


def changes(rows, last):
    """[(scope, its rows)]: within an assembly, across a change, all, and the last step into the target (`last_step`:
    the ids whose last release is `last`, the release just before the target)."""
    return [(c, [r for r in rows if c == "all" or r["change"] == c]) for c in ("within", "across", "all")] + [
        (ST.LAST_STEP, [r for r in rows if r["release"] == last])]


def headlines(org, link_rows, answer_rows, strict_out=None, last=None):
    """The headline numbers with intervals over lineages (`headlines.tsv`), each two ways: `exact` (the gene the
    sequence names) and `right` (that gene or one holding part of its sequence); recorded links per link and per old
    gene. Ensembl's record judged by sequence: both halves (`fold` = `both`). The retired ids' rows, IDTrack's
    (`of_idtrack` = 1) and those of the record's tiers, the instrument and the rule on gene models beside them, on
    every half (`stricter.HALVES`); each row with its judged lineages (`clusters`) and the half's units left out as
    seen and out of the stricter row. The rows of a sealed route (`sealed` of the route the headline reads,
    `headline_route`: IDTrack's) on the halves held out lie in `headlines_sealed.tsv`. Primary assembly; patches and
    haplotypes as rows of their own (`region`)."""
    out = []

    def add(name, scope, region, rows, hit, note="", half="both", left=(0, 0)):
        k, n, r, lo, hi = boot(rows, lambda x: x["lineage"], hit)
        out.append(dict(name=name, fold=half, scope=scope, region=region, k=k, n=n, rate=r, lower=lo, upper=hi,
                        clusters=FO.judged_units(rows, lambda x: x["lineage"]), left_out=left[0],
                        strict_left_out=left[1], of_idtrack=int(sealed(headline_route(name))), note=note))

    def judged(r, f="verdict"):
        return r.get(f) in JUDGED and r.get(f) != "copy"

    def exact(f):
        return lambda r: r.get(f) == "same"

    def right(f):
        return lambda r: r.get(f) in RIGHT

    _, both, gone = FO.halves(link_rows, "sequence", lambda r: r["lineage"])[2]
    scopes = ["within", "across", "all"] + sorted({f"{r['assembly']} to {r['target_assembly']}" for r in both})
    for region in REGIONS:
        for scope in scopes:
            def inscope(r):
                return scope == "all" or r["change"] == scope or f"{r['assembly']} to {r['target_assembly']}" == scope
            rows = [r for r in both if inscope(r) and r["x_region"] == region]
            single = [r for r in rows if r["multicopy"] == 0 and judged(r)]
            for how, f in (("exact", exact), ("right", right)):
                add(f"recorded_links_{how}", scope, region, single, f("verdict"),
                    "per link, multi-copy old genes apart", left=(gone, 0))
            by_x = collections.defaultdict(list)
            for r in rows:
                by_x[(r["x"], r["L"])].append(r)
            xs = [dict(lineage=v[0]["lineage"], best=min((r["verdict"] for r in v), key=ORDER.index), n=len(v),
                       all_right=all(r["verdict"] in RIGHT for r in v)) for v in by_x.values()
                  if v[0]["x_class"] in I.NAMED]
            add("recorded_old_genes_include_exact", scope, region, xs, lambda r: r["best"] == "same",
                "per old gene: its recorded successors include the gene its sequence names", left=(gone, 0))
            add("recorded_old_genes_include_right", scope, region, xs, lambda r: r["best"] in RIGHT, left=(gone, 0))
            add("recorded_old_genes_every_successor_right", scope, region, xs, lambda r: r["all_right"],
                "per old gene: every recorded successor is that gene or holds part of it", left=(gone, 0))
    for half, rows_h, gone, strict in ST.halves(answer_rows, "sequence", lambda r: r["lineage"], strict_out or {}):
        def put(name, scope, region, rows, hit, note=""):
            add(name, scope, region, rows, hit, note, half, (gone, strict))
        for region in REGIONS:
            prim = [r for r in rows_h if r["region"] == region]
            for change, rows in changes(prim, last):
                none = [r for r in rows if r["record"] == "none"]
                put("no_recorded_successor_one_gene_by_sequence", change, region, none,
                    lambda r: r["seq_class"] in I.NAMED, "after the gene, transcript and translation records")
                for grp in sorted({r["group"] for r in none}):
                    put("no_recorded_successor_one_gene_by_sequence", change + "|" + grp, region,
                        [r for r in none if r["group"] == grp], lambda r: r["seq_class"] in I.NAMED,
                        "by old biotype group")
                put("no_recorded_successor_aligned_no_gene", change, region, none, lambda r: r["seq_class"] == "none")
                put("no_recorded_successor_instrument_abstains", change, region, none,
                    lambda r: r["seq_class"] in ("unaligned", "no_sequence"))
                put("gene_record_none_but_second_tier", change, region, [r for r in rows if not r["walk_n"]],
                    lambda r: r["record"] == "transcript_or_translation",
                    "what the transcript and translation record adds")
                label = {"within": "not independent of place", "across": "independent of place"}.get(change, "")
                inf = [r for r in rows if r.get("idtrack_route") == "inferred" and judged(r, "idtrack_verdict")]
                for how, f in (("exact", exact), ("right", right)):
                    put(f"idtrack_inferred_{how}", change, region, inf, f("idtrack_verdict"), label)
                for via in sorted({r.get("idtrack_via", "") for r in inf}):
                    sub = [r for r in inf if r.get("idtrack_via") == via]
                    put("idtrack_inferred_exact", change + "|via " + via, region, sub, exact("idtrack_verdict"),
                        "by the kind of evidence of the bridge; " + label)
                    put("idtrack_inferred_right", change + "|via " + via, region, sub, right("idtrack_verdict"), label)
                rec = [r for r in rows if r.get("idtrack_route") == "recorded" and judged(r, "idtrack_verdict")]
                for how, f in (("exact", exact), ("right", right)):
                    put(f"idtrack_recorded_{how}", change, region, rec, f("idtrack_verdict"))
                one = [r for r in rows if r["record"] == "none" and r["seq_class"] in I.NAMED]
                put("idtrack_reaches_gene_where_record_ends", change, region, one,
                    lambda r: reaches(r, "idtrack"), "exactly that gene: the gain of inferred links over the record")
                put("idtrack_other_gene_where_record_ends", change, region, one,
                    lambda r: r.get("idtrack_verdict") in ("touch", "elsewhere", "no_gene"))
                put("place_rule_reaches_gene_where_record_ends", change, region, one,
                    lambda r: reaches(r, "place_rule"),
                    "the rule on gene models (place), no answer of IDTrack; the lines of IDTrack's rows of the half")
                put("place_rule_other_gene_where_record_ends", change, region, one,
                    lambda r: r.get("place_rule_verdict") in ("touch", "elsewhere", "no_gene"))
                ab = [r for r in rows if r["record"] == "none" and r["seq_class"] in ("none",)]
                put("idtrack_answers_where_sequence_has_no_gene", change, region, ab,
                    lambda r: r.get("idtrack_route") not in (None, "", "none"), "harm where the gene is gone")
                put("place_rule_answers_where_sequence_has_no_gene", change, region, ab,
                    lambda r: r.get("place_rule_n", 0) > 0)
                tie = [r for r in rows if r.get("idtrack_tie") == 1 and judged(r, "idtrack_verdict")]
                put("idtrack_ties_include_gene", change, region, tie, exact("idtrack_verdict"))
    write_halves(org, "headlines.tsv", HEADLINE_COLS, out, of_idtrack=lambda r: r["of_idtrack"])
    return out


ROUTES = ("idtrack", "history", "walk", "tier2", "symbol", "place_rule")
# The sources each route reads (`experiments/composed.py`): `history` is IDTrack without bridges, IDTrack's; the walk,
# the second tier, the name at the last release read in the target's names and the rule on gene models read Ensembl's
# annotation and record alone. No route here is composed.
ROUTE_SOURCES = {"history": ("idtrack",), "walk": ("ensembl",), "tier2": ("ensembl",), "symbol": ("ensembl",),
                 "place_rule": ("ensembl",)}


def sealed(route):
    """Whether the held-out rows of `route` are sealed (`composed.sealed`): IDTrack's routes, `history` among them."""
    return CO.sealed(ROUTE_SOURCES, route)


def headline_route(name):
    """The route a headline reads: the route its name begins with (`idtrack_...`, `place_rule_...`), else Ensembl's
    record (`walk`: the recorded links, their tiers and the instrument)."""
    return next((r for r in sorted(ROUTES, key=len, reverse=True) if name.startswith(r + "_")), "walk")


def outcome(r, route):
    """One rule for every route's answer on a line whose sequence names one gene: `exact` (the answer is that one
    gene), `includes` (the answer holds it among others), `part` (its best gene holds part of the old gene's
    sequence), `wrong` (an answer, none of these), `none` (no answer)."""
    n = r.get(f"{route}_n") or 0
    v = r.get(f"{route}_verdict")
    if not n or v in (None, "", "no_answer"):
        return "none"
    if v == "same":
        return "exact" if n == 1 else "includes"
    if v == "part":
        return "part"
    return "wrong"


def reaches(r, route):
    """One rule of reaching the gene for every route where the record ends: the answer is exactly the one gene the
    sequence names (`outcome` `exact`); an answer that holds it among others is `includes`, not `reaches`. The rule on
    gene models names one gene at most (family D's place: classes `one` and `dominant` name one gene, every other
    class none), so its answer is never `includes`; IDTrack's tie can be."""
    return outcome(r, route) == "exact"


def paired_boot(rows, a, b, hit, seed=20261130, reps=1000):
    """(share for a, share for b, difference, its 95 % interval) on the same rows, bootstrap over lineages."""
    import numpy as np

    by = collections.defaultdict(lambda: [0, 0, 0])
    for r in rows:
        c = by[r["lineage"]]
        c[0] += 1
        c[1] += hit(outcome(r, a))
        c[2] += hit(outcome(r, b))
    if not by:
        return "", "", "", "", ""
    cl = np.array(list(by.values()), dtype=float)
    n = cl[:, 0].sum()
    pa, pb = cl[:, 1].sum() / n, cl[:, 2].sum() / n
    est = np.concatenate([(cl[ix, 1].sum(axis=1) - cl[ix, 2].sum(axis=1)) / cl[ix, 0].sum(axis=1)
                          for ix in _resample(len(cl), seed, reps)])
    lo, hi = np.quantile(est, [0.025, 0.975])
    return round(pa, 4), round(pb, 4), round(pa - pb, 4), round(float(lo), 4), round(float(hi), 4)


PAIRED_COLS = ["fold", "region", "change", "lines", "other", "measure", "n", "units", "left_out", "strict_left_out",
               "idtrack", "other_rate", "difference", "lower", "upper"]


def paired(org, answer_rows, strict_out=None, last=None):
    """IDTrack against every other route on the same lines (`paired.tsv`), on every half (`stricter.HALVES`): the
    retired ids whose sequence names one gene at the target, every line in the denominator (no answer counts as not
    right); all such lines, and those where Ensembl's record (both tiers) ends; per change of assembly and the last
    step into the target (`changes`). Each row with its judged lineages (`units`) and the half's units left out as
    seen and out of the stricter row; the rows of the halves held out lie in `paired_sealed.tsv`."""
    out = []
    for half, rows_h, gone, strict in ST.halves(answer_rows, "sequence", lambda r: r["lineage"], strict_out or {}):
        for region in REGIONS:
            named = [r for r in rows_h if r["region"] == region and r["seq_class"] in I.NAMED]
            for change, base_rows in changes(named, last):
                ends = [r for r in base_rows if r["record"] == "none"]
                for subset, rows in (("all", base_rows), ("record_ends", ends)):
                    cell = dict(fold=half, region=region, change=change, lines=subset,
                                units=FO.judged_units(rows, lambda r: r["lineage"]), left_out=gone,
                                strict_left_out=strict)
                    for other in ROUTES[1:]:
                        for how, hit in (("exact", lambda o: o == "exact"),
                                         ("right", lambda o: o in ("exact", "includes", "part")),
                                         ("wrong", lambda o: o == "wrong")):
                            pa, pb, d, lo, hi = paired_boot(rows, "idtrack", other, hit)
                            out.append(dict(cell, other=other, measure=how, n=len(rows), idtrack=pa, other_rate=pb,
                                            difference=d, lower=lo, upper=hi))
                    cnt = collections.Counter((outcome(r, "idtrack"), outcome(r, "walk"), outcome(r, "symbol"))
                                              for r in rows)
                    for (i, w, sy), v in sorted(cnt.items()):
                        out.append(dict(cell, other="crossed", measure=f"idtrack={i};walk={w};symbol={sy}", n=v))
    write_halves(org, "paired.tsv", PAIRED_COLS, out)
    return out


def run(org, label, harness_run=None):
    LABEL["label"] = label
    pr = Products(org)
    units = U.Units(org, P.TARGET)
    last = ST.release_before(H.gtf_releases(org), P.TARGET)
    ctl = controls(pr, org)
    link_rows, _ = links(pr, org, ctl)
    answer_rows = answers(pr, org, units)
    strict = strict_out(org, units, answer_rows)
    answers_summary(org, answer_rows, strict, last)
    headlines(org, link_rows, answer_rows, strict, last)
    paired(org, answer_rows, strict, last)
    if harness_run:
        undetermined(pr, org, harness_run.format(organism=org))
    place_vs_sequence(pr, org)
    print(f"{org}: scores written to {scores_dir(org)}", flush=True)


def main(argv=None):
    import argparse

    ap = argparse.ArgumentParser(prog="python -m idtrack_reproducibility.experiments.sequence.score")
    ap.add_argument("--organism", action="append", default=[], required=True)
    ap.add_argument("--scope", default="pilot", choices=sorted(P.SCOPES))
    ap.add_argument("--thresholds", default="primary", help="the thresholds file: primary, or ensembl")
    ap.add_argument("--harness-run", help="the harness's scored run folder whose undetermined lines are scored again "
                                          "(`{organism}` stands for each organism)")
    ap.add_argument("--label", required=True, help="IDTrack's version label, which names the outputs")
    a = ap.parse_args(argv)
    P.configure(a.scope, a.thresholds)
    for org in a.organism:
        run(org, a.label, harness_run=a.harness_run)

if __name__ == "__main__":
    main()
