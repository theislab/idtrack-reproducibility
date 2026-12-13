"""The uc_lists counts recomputed row by row (docs/experiments/uc_lists.md, "Scoring"; no scoring function of the
repository is called): for every deposit read by a mode, every route's answer and IDTrack 0.2.0's answer to each row
judged against the row's truth: right when the answer is one gene among the truth's genes (a split truth holds
several), wrong when it is one other gene, several, or none; counted over the judged rows (truth status "one", a truth
gene in the target, truth class not "none"), with and without the tokens repeated in the list, and over the rows at
issue (those exact matching does not get right).

Usage: python lists.py
Reads (data root, experiments/uc_lists/derived/): reference/deposits.tsv, routes/<content>.truth.tsv.gz,
routes/<content>.tsv.gz and answers/idtrack_0.2.0/<organism>/<content>.tsv.gz of every deposit with a mode.
Writes: out/lists_counts.tsv in the group's output folder (one row per deposit, route and repetition mode: judged rows,
right, wrong, several, none, rows at issue and right among them, ...); the build_recomputed.py values of uc_lists and
fig3.table / fig3.one are sums of its rows.
"""
import collections, os, sys
import numpy as np
import pandas as pd

from common import DATA, out_folder

DR = f"{DATA}/experiments/uc_lists/derived"
OUT = str(out_folder("usecases") / "out")
os.makedirs(OUT, exist_ok=True)
dep = pd.read_csv(f"{DR}/reference/deposits.tsv", sep="\t", dtype=str, keep_default_na=False)
dep = dep[dep["mode"] != ""]
ROUTES = ["exact_target", "committee", "updater_target", "two_line", "table_right", "table_right_join",
          "table_right_tiers", "table_before", "table_after", "table_hand", "idtrack_undated", "idtrack_selfdated",
          "idtrack_given", "idtrack_undated_recorded", "idtrack_selfdated_recorded"]
rows = []
for d in dep.itertuples():
    tr = pd.read_csv(f"{DR}/routes/{d.content}.truth.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    ro = pd.read_csv(f"{DR}/routes/{d.content}.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    an = pd.read_csv(f"{DR}/answers/idtrack_0.2.0/{d.organism}/{d.content}.tsv.gz", sep="\t", dtype=str,
                     keep_default_na=False)
    al = pd.concat([ro, an])
    piv = al.pivot_table(index="row", columns="route", values="answer", aggfunc="first")
    st = al.pivot_table(index="row", columns="route", values="status", aggfunc="first")
    tr = tr.set_index("row")
    # repeated in list: the token on more than one row of the list
    rep = tr["token"].map(tr["token"].value_counts()) > 1
    judged = (tr.truth_status == "one") & (tr.truth_target != "") & (tr.truth_class != "none")
    for route in ROUTES:
        if route not in piv.columns:
            continue
        a = piv[route].reindex(tr.index).fillna("")
        s = st[route].reindex(tr.index).fillna("")
        ngenes = a.map(lambda x: len(set(x.replace("|", " ").split())))
        tset = tr.truth_target.map(lambda x: set(x.replace("|", " ").split()))
        inset = pd.Series([x.strip() in t for x, t in zip(a, tset)], index=tr.index)
        right = (ngenes == 1) & inset   # one gene, among the truth's genes (a split truth holds several)
        wrong = (ngenes == 1) & ~inset
        multi_truth = (tset.map(len) > 1)
        several = ngenes > 1
        none = ngenes == 0
        if route == "exact_target":
            exact_right = right.copy()
        issue = ~exact_right
        for repmode, keep in (("norep", judged & ~rep), ("withrep", judged)):
            rows.append(dict(content=d.content, organism=d.organism, mode=d.mode, input=d.input, fold=d.fold,
                             series=d.series, route=route, rep=repmode, n=int(keep.sum()),
                             right=int((right & keep).sum()), wrong=int((wrong & keep).sum()),
                             several=int((several & keep).sum()), none=int((none & keep).sum()),
                             at_issue_n=int((keep & issue).sum()), at_issue_right=int((keep & issue & right).sum()),
                             truth_none_rows=int(((tr.truth_class == "none") & (tr.truth_status == "one")).sum()),
                             rep_rows=int((judged & rep).sum()), multi_truth=int((keep & multi_truth).sum()),
                             right_on_multi=int((keep & multi_truth & right).sum())))
    print(d.content[:8], d.organism, d.mode, d.fold, len(tr), file=sys.stderr)
df = pd.DataFrame(rows)
df.to_csv(f"{OUT}/lists_counts.tsv", sep="\t", index=False)
