"""The instrument: each gene's fingerprint in each table, the controls, the null, the threshold and every gene's partners.

    python -m idtrack_reproducibility.experiments.expression_twice.fingerprints [--threads 8] [--chunk 1000]

Reads `prepared/` and the Compara homologies of the store; writes, in `<experiments>/expression_twice/fingerprints/`:

- `rank_<statistic>_<release>.npy` (float32, genes by shared samples; rebuildable): each gene's ranks across the shared
  samples (of log2(TPM + 1) for `all`, of its residual after its tissue means for `within`), centred and scaled to unit
  norm, so that the dot product of two rows is their Spearman correlation; a row without variance is zero;
- `null_hard.tsv`, `null_random.tsv`, `control.tsv`: the pairs of the hard null, of the random null and of the
  positive control (`old_row`, `new_row`, `kind`, `s_all`, `s_within`);
- `partners.tsv`: for every evaluable gene of the earlier table, the `top` rows of the later table by `s_within`
  (`old_row`, `rank`, `new_row`, `s_within`, `s_all`), and `partner_counts.tsv`: how many rows reach the threshold;
- `instrument.json`: the sizes, the threshold, the false acceptance on both nulls and the control's false negatives.

The threshold is computed here from the hard null by the rule of `thresholds.toml` and stored; nothing downstream
chooses it again.
"""
import argparse
import gzip
import json
import os
import sys
import time

import numpy as np
import pandas as pd

from idtrack_reproducibility.experiments.expression_twice import prepare as P
from idtrack_reproducibility.experiments.expression_twice import sources, store

STATS = ("all", "within")


def out(*parts):
    p = os.path.join(store.base(), "fingerprints", *parts)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    return p


def load_genes(release):
    return pd.read_csv(P.out(f"genes_{release}.tsv"), sep="\t", dtype={"version": str, "symbol": str},
                       keep_default_na=False, na_values=[""])


def shared_samples():
    s = pd.read_csv(P.out("samples.tsv"), sep="\t", dtype=str, keep_default_na=False)
    return s[s["shared"] == "True"].reset_index(drop=True)


def unit_ranks(x):
    """Rows of `x` ranked (ties averaged), centred and scaled to unit norm; a constant row becomes zeros."""
    r = np.array(pd.DataFrame(x).rank(axis=1, method="average").to_numpy(dtype=np.float64), copy=True)
    r -= r.mean(axis=1, keepdims=True)
    n = np.sqrt((r * r).sum(axis=1, keepdims=True))
    with np.errstate(invalid="ignore", divide="ignore"):
        r = np.where(n > 0, r / n, 0.0)
    return r.astype(np.float32), n[:, 0] > 0


def residuals(x, codes, k):
    """Each value minus its tissue's mean for that gene (rows are genes, columns samples)."""
    y = x.astype(np.float64)
    for t in range(k):
        m = codes == t
        y[:, m] -= y[:, m].mean(axis=1, keepdims=True)
    return y


def build_ranks(release, codes, k, chunk, log):
    log_m = np.load(P.out(f"log_{release}.npy"), mmap_mode="r")
    g, n = log_m.shape
    mats = {s: np.lib.format.open_memmap(out(f"rank_{s}_{release}.npy") + ".tmp.npy", mode="w+", dtype=np.float32,
                                         shape=(g, n)) for s in STATS}
    var = {s: np.zeros(g, dtype=bool) for s in STATS}
    t0 = time.time()
    for i in range(0, g, chunk):
        x = np.asarray(log_m[i:i + chunk])
        mats["all"][i:i + len(x)], var["all"][i:i + len(x)] = unit_ranks(x)
        mats["within"][i:i + len(x)], var["within"][i:i + len(x)] = unit_ranks(residuals(x, codes, k))
        log(f"ranks {release}: {min(g, i + chunk):,} of {g:,}, {time.time() - t0:.0f} s")
    for s in STATS:
        mats[s].flush()
        del mats[s]
        os.replace(out(f"rank_{s}_{release}.npy") + ".tmp.npy", out(f"rank_{s}_{release}.npy"))
    return var


def ranks(statistic, release):
    return np.load(out(f"rank_{statistic}_{release}.npy"), mmap_mode="r")


def pair_stats(old_rows, new_rows, batch=20000):
    """s_all and s_within of the pairs (old row i, new row j)."""
    old_rows, new_rows = np.asarray(old_rows, dtype=np.int64), np.asarray(new_rows, dtype=np.int64)
    res = {}
    for s in STATS:
        a, b = ranks(s, sources.OLD), ranks(s, sources.NEW)
        v = np.empty(len(old_rows), dtype=np.float32)
        for i in range(0, len(old_rows), batch):
            o, n = old_rows[i:i + batch], new_rows[i:i + batch]
            uo, io = np.unique(o, return_inverse=True)
            un, in_ = np.unique(n, return_inverse=True)
            v[i:i + batch] = np.einsum("ij,ij->i", np.asarray(a[uo])[io], np.asarray(b[un])[in_])
        res[f"s_{s}"] = v
    return res


def paralogs():
    """Pairs (gene, paralog) of human genes in Ensembl Compara at the later release, both directions."""
    pairs = set()
    for url in sources.HOMOLOGIES:
        if not url.endswith(".tsv.gz"):
            continue
        with gzip.open(store.local(url), "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            c = {h: i for i, h in enumerate(head)}
            gi, ti, si, hi = c["gene_stable_id"], c["homology_type"], c["homology_species"], c["homology_gene_stable_id"]
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[si] == "homo_sapiens" and "paralog" in f[ti]:
                    pairs.add((f[gi], f[hi]))
                    pairs.add((f[hi], f[gi]))
    return pairs


KINDS = ["paralog", "antisense", "tandem", "overlap_same_strand", "neighbour"]


def positional(old, new, k):
    """For each row of `old`, the rows of `new` with another id that are its antisense genes (overlapping, other
    strand), its tandem neighbours (the nearest non-overlapping gene on the same strand on each side), genes that
    overlap it on the same strand, and its `k` nearest genes on the same chromosome (distance between spans, overlap
    0; ties in start order): {(old row, new row): set of kinds}."""
    out_pairs = {}
    for chrom, o in old.groupby("chrom"):
        n = new[new["chrom"] == chrom].sort_values("start")
        if n.empty:
            continue
        ns, ne, nr, ni, nd = (n[c].to_numpy() for c in ("start", "end", "row", "id", "strand"))
        for row, gid, s, e, st in zip(o["row"], o["id"], o["start"], o["end"], o["strand"]):
            idx = np.flatnonzero(ni != gid)
            d = np.maximum(0, np.maximum(ns[idx] - e, s - ne[idx]))
            same = nd[idx] == st
            kinds = {}
            for j in idx[np.argsort(d, kind="stable")[:k]]:
                kinds.setdefault(int(nr[j]), set()).add("neighbour")
            for j in idx[(d == 0) & ~same]:
                kinds.setdefault(int(nr[j]), set()).add("antisense")
            for j in idx[(d == 0) & same]:
                kinds.setdefault(int(nr[j]), set()).add("overlap_same_strand")
            for side in (ns[idx] > e, ne[idx] < s):  # right of it, left of it
                m = np.flatnonzero(same & side & (d > 0))
                if len(m):
                    kinds.setdefault(int(nr[idx[m[np.argmin(d[m])]]]), set()).add("tandem")
            for j, kk in kinds.items():
                out_pairs.setdefault((int(row), j), set()).update(kk)
    return out_pairs


def hard_null(persisting, new_eval, old_id, new_id, k):
    """The hard null's pairs with a column per kind (`KINDS`) and `kind`, the first kind of the pair in that order."""
    pairs = positional(persisting[["row", "id", "chrom", "start", "end", "strand"]],
                       new_eval[["row", "id", "chrom", "start", "end", "strand"]], k)
    para_of = {}
    for g_, p_ in paralogs():
        para_of.setdefault(g_, []).append(p_)
    new_eval_by_id = dict(zip(new_eval["id"], new_eval["row"]))
    for r, i in zip(persisting["row"], persisting["id"]):
        for p_ in para_of.get(i.split("_")[0], []):
            if p_ in new_eval_by_id:
                pairs.setdefault((int(r), int(new_eval_by_id[p_])), set()).add("paralog")
    recs = [(o, n, *(kd in kk for kd in KINDS)) for (o, n), kk in pairs.items() if old_id[o] != new_id[n]]
    hard = pd.DataFrame(recs, columns=["old_row", "new_row"] + KINDS)
    hard["kind"] = hard[KINDS].idxmax(axis=1)
    return hard


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--chunk", type=int, default=1000)
    ap.add_argument("--skip-ranks", action="store_true", help="reuse the stored rank matrices")
    a = ap.parse_args(argv)
    th = P.thresholds()
    log = lambda m: print(m, flush=True)  # noqa: E731
    t0 = time.time()
    sh = shared_samples()
    codes, names = pd.factorize(sh["tissue"])
    old, new = load_genes(sources.OLD), load_genes(sources.NEW)
    var = {}
    for release in (sources.OLD, sources.NEW):
        if a.skip_ranks and all(os.path.exists(out(f"rank_{s}_{release}.npy")) for s in STATS):
            var[release] = {s: np.abs(ranks(s, release)).max(axis=1) > 0 for s in STATS}
        else:
            var[release] = build_ranks(release, codes, len(names), a.chunk, log)
    for release, g in ((sources.OLD, old), (sources.NEW, new)):
        pd.DataFrame({"row": g["row"], "var_all": var[release]["all"], "var_within": var[release]["within"]}).to_csv(
            out(f"rows_{release}.tsv"), sep="\t", index=False)
    meta = dict(shared_samples=len(sh), tissues=len(names))

    new_by_id = dict(zip(new["id"], new["row"]))
    new_eval = new[new["evaluable"]]
    old_eval = old[old["evaluable"]]
    persisting = old_eval[old_eval["id"].isin(new_by_id)]

    # The hard null: paralogs, antisense genes, tandem and other neighbours of persisting genes, among the later
    # table's evaluable genes.
    old_id = dict(zip(old["row"], old["id"]))
    new_id = dict(zip(new["row"], new["id"]))
    hard = hard_null(persisting, new_eval, old_id, new_id, th["null"]["neighbours"])
    st = pair_stats(hard["old_row"], hard["new_row"])
    for k_, v in st.items():
        hard[k_] = v
    hard.to_csv(out("null_hard.tsv"), sep="\t", index=False)
    q = th["null"]["quantile"]
    threshold = float(np.quantile(hard["s_within"], q))
    threshold_all = float(np.quantile(hard["s_all"], q))
    log(f"hard null: {len(hard):,} pairs, threshold s_within {threshold:.4f} (s_all at the same quantile "
        f"{threshold_all:.4f})")

    # The random null.
    rng = np.random.default_rng(th["null"]["seed"])
    m = th["null"]["random_pairs"]
    o = rng.choice(old_eval["row"].to_numpy(), size=m)
    n = rng.choice(new_eval["row"].to_numpy(), size=m)
    keep = np.array([old_id[x] != new_id[y] for x, y in zip(o, n)])
    rnd = pd.DataFrame({"old_row": o[keep], "new_row": n[keep], "kind": "random"})
    st = pair_stats(rnd["old_row"], rnd["new_row"])
    for k_, v in st.items():
        rnd[k_] = v
    rnd.to_csv(out("null_random.tsv"), sep="\t", index=False)

    # The positive control: same id, version and collapsed exons, evaluable in the earlier table.
    nv = new.set_index("id")
    ctl = persisting[persisting.apply(lambda r: r["version"] == nv.at[r["id"], "version"]
                                      and r["exons"] == nv.at[r["id"], "exons"], axis=1)]
    control = pd.DataFrame({"old_row": ctl["row"].to_numpy(), "new_row": [new_by_id[i] for i in ctl["id"]],
                            "kind": "control"})
    st = pair_stats(control["old_row"], control["new_row"])
    for k_, v in st.items():
        control[k_] = v
    control.to_csv(out("control.tsv"), sep="\t", index=False)

    # Every evaluable gene of the earlier table against every row of the later table: its best rows and partners.
    top = th["truth"]["top"]
    a_w = ranks("within", sources.OLD)
    b_w = np.asarray(ranks("within", sources.NEW))
    b_a = ranks("all", sources.NEW)
    a_a = ranks("all", sources.OLD)
    rows = old_eval["row"].to_numpy()
    recs, counts = [], []
    t1 = time.time()
    for i in range(0, len(rows), a.chunk):
        rr = rows[i:i + a.chunk]
        sw = np.asarray(a_w[rr]) @ b_w.T
        cnt = (sw >= threshold).sum(axis=1)
        part = np.argpartition(-sw, top, axis=1)[:, :top]
        for j, r in enumerate(rr):
            best = part[j][np.argsort(-sw[j, part[j]], kind="stable")]
            sa = np.asarray(b_a[best]) @ np.asarray(a_a[r])
            for k_, (c, v, w) in enumerate(zip(best, sw[j, best], sa)):
                recs.append((int(r), k_ + 1, int(c), float(v), float(w)))
            counts.append((int(r), int(cnt[j])))
        log(f"partners: {min(len(rows), i + a.chunk):,} of {len(rows):,}, {time.time() - t1:.0f} s")
    pd.DataFrame(recs, columns=["old_row", "rank", "new_row", "s_within", "s_all"]).to_csv(
        out("partners.tsv"), sep="\t", index=False, float_format="%.5f")
    pd.DataFrame(counts, columns=["old_row", "partners"]).to_csv(out("partner_counts.tsv"), sep="\t", index=False)

    meta.update(
        rows=dict(old=len(old), new=len(new)), evaluable=dict(old=len(old_eval), new=len(new_eval)),
        persisting_evaluable=len(persisting),
        hard_null=dict(pairs=len(hard), **{kd: int(hard[kd].sum()) for kd in KINDS}),
        quantile=q, threshold_s_within=threshold, s_all_at_quantile=threshold_all,
        false_acceptance=dict(hard=float((hard["s_within"] >= threshold).mean()),
                              **{kd: float((hard.loc[hard[kd], "s_within"] >= threshold).mean()) for kd in KINDS},
                              random=float((rnd["s_within"] >= threshold).mean()), random_pairs=len(rnd)),
        control=dict(genes=len(control), below=int((control["s_within"] < threshold).sum()),
                     false_negative=float((control["s_within"] < threshold).mean())),
        seconds=round(time.time() - t0, 1))
    with open(out("instrument.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    log(json.dumps(meta))
    return 0


if __name__ == "__main__":
    sys.exit(main())
