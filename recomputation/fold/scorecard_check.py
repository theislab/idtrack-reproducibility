"""Recompute the scorecard's verdicts from the sealed difference of each row (halves_mine.tsv, written by
halves_recompute.py) by design.SCORECARD's rule, written out here from its words: ahead lo>0; within -m<=lo<=0;
between lo<-m<=hi; behind hi<-m; few under 30. The constant is read from the module's text (`ast`), not imported."""
import csv, ast

from common import REPO, out_folder

OUT = out_folder("fold")
src = open(REPO / "src/idtrack_reproducibility/paper/design.py").read()
tree = ast.parse(src)
SC = next(ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign) and n.targets[0].id == "SCORECARD")
m = SC["margin_points"] / 100
H = {r["key"]: r for r in csv.DictReader(open(OUT / "halves_mine.tsv"), delimiter="\t")}
S = {r["idtrack_key"]: r for r in csv.DictReader(open(REPO / "results/paper/scorecard.tsv"), delimiter="\t")}
for row in SC["rows"]:
    k = row["idtrack"]; dk = row["difference"]; got = S[k]["verdict"]
    if not row["careful"]:
        mine = "none"
    elif not dk:
        u = float(H[k]["sealed_units"]); mine = "few" if u < 30 else "none"
    else:
        h = H[dk]; e, lo, hi, u = (float(h[f"sealed_{c}"]) for c in ("estimate", "low", "high", "units"))
        s = row["sign"]; e, lo, hi = s * e, min(s * lo, s * hi), max(s * lo, s * hi)
        mine = "few" if u < 30 else "ahead" if lo > 0 else "within" if lo >= -m else "behind" if hi < -m else "between"
        print(f"{row['kind'][:45]:45s} diff {e:+.4f} [{lo:+.4f},{hi:+.4f}] units {int(u)}", end=" ")
        # also: distance of the decisive bound from its threshold, in points
    print(f"| verdict committed {got:8s} mine {mine:8s} {'AGREE' if got == mine else 'DIFFER'}")
