"""The two inputs of the fine-tuning arms: which of the screen's genes get a token of scGPT's vocabulary in each.

    python -m idtrack_reproducibility.experiments.uc_models.arms --label <v>

Both arms feed the tutorial's 5,060 genes in the screen's order; they differ only in the token each gene gets
(docs/experiments/uc_models.md, "The fine-tuning arms"):

- `exact`: the tutorial as written: the gene's symbol where it is a token of the vocabulary, else `<pad>`;
- `read`: the same, except that every gene IDTrack's reading (`READ_ROUTE`: the symbol read at the release the list's
  dating gives, recorded and inferred links, to the vocabulary's release; its answers stored under the label) reaches
  as exactly one token gets that token. A gene IDTrack reaches as several tokens (a tie) or as none keeps the
  tutorial's token, as the experiment's routes feed nothing for a tie. Two genes read as one token both feed it, each at
  its own position with its own value, as scGPT reads any input.

The step reads the tables `score_perturb` made (`tables/<label>/perturb_genes.tsv.gz`, whose rows are the screen's
genes in the AnnData file's order) and the splits `finetune prepare` made (`finetune/splits.tsv`), and writes
`derived/finetune/<label>/arms.tsv` and three tables under `derived/tables/<label>/`:

- `arms.tsv`: per gene, its id, symbol, the truth (the model's own id table, as in `perturb_genes.tsv.gz`), its token
  in each arm (empty: `<pad>`), where the `read` token comes from (`idtrack`, `tutorial`), whether it is a target and
  the perturbed cells of its conditions;
- `finetune_inputs.tsv`: per arm, the genes fed and padded, their share of the expression, the tokens fed by two or more
  genes, the tokens the truth judges wrong, the targets and perturbed cells padded, and the genes whose token differs
  from the `exact` arm's;
- `finetune_inputs_targets.tsv`: per target, its token in each arm and whether it is padded;
- `finetune_splits.tsv`: per split seed, the test conditions and those whose target `exact` pads (endpoint (a)).

The two tables of the arms carry the screen's half (`fold`, of the unit `perturb.UNIT`). Where the screen is held out
(`fold.held_out`), the row of the arm `read` lies in the sealed twin `finetune_inputs_sealed.tsv` with the arm
`exact`'s, and `finetune_inputs_targets.tsv` keeps the columns of the arm `read` (`READ_COLUMNS`) empty, its rows whole
in `finetune_inputs_targets_sealed.tsv` (`portal.write_halves`); `finetune_splits.tsv` reads no answer of IDTrack.
"""
import argparse
import csv
import gzip
import os

from idtrack_reproducibility.experiments import composed as CO
from idtrack_reproducibility.experiments.uc_models import layout as LY

READ_ROUTE = "idtrack_inferred:given"
ARMS = ("exact", "read")
# The sources of each arm (`experiments/composed.py`): `exact` the tutorial as written; `read` IDTrack's reading, else
# the tutorial's token.
ROUTE_SOURCES = {"exact": ("tutorial",), "read": ("idtrack", "tutorial")}
READ_COLUMNS = ("read", "read_from", "padded_read")
"""The columns of `finetune_inputs_targets.tsv` that the arm `read`, and so IDTrack's answers, gives."""


def _tsv(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _write(path, rows, columns=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    columns = columns or (list(rows[0]) if rows else [])
    with open(path + ".tmp", "w") as fh:
        w = csv.DictWriter(fh, columns, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.replace(path + ".tmp", path)


def one(token):
    """The token a route feeds: one token, or '' for none and for a tie (several tokens)."""
    token = (token or "").strip()
    return token if token and len(token.split()) == 1 else ""


def build(genes, conditions):
    """The rows of `arms.tsv` from the rows of `perturb_genes.tsv.gz` and of `conditions.tsv`."""
    cells = {}
    for c in conditions:
        for t in c["targets"].split():
            cells[t] = cells.get(t, 0) + int(c["cells"])
    rows = []
    for g in genes:
        ex, rd = one(g["exact"]), one(g[READ_ROUTE])
        rows.append(dict(line=g["line"], gene_id=g["gene_id"], symbol=g["symbol"], expression=g["expression"],
                         truth=g["truth"], exact=ex, read=rd or ex, read_from="idtrack" if rd else "tutorial",
                         target="yes" if g["symbol"] in cells else "no", cells=cells.get(g["symbol"], 0)))
    return rows


def inputs(rows, half=""):
    """`finetune_inputs.tsv`: what each arm feeds; `half` the screen's (`fold`)."""
    total = sum(float(r["expression"]) for r in rows) or 1.0
    out = []
    for arm in ARMS:
        fed = [r for r in rows if r[arm]]
        count = {}
        for r in fed:
            count[r[arm]] = count.get(r[arm], 0) + 1
        targets = [r for r in rows if r["target"] == "yes"]
        padded_t = [r for r in targets if not r[arm]]
        out.append(dict(arm=arm, fold=half, genes=len(rows), fed=len(fed), padded=len(rows) - len(fed),
                        expression_share_fed=round(sum(float(r["expression"]) for r in fed) / total, 5),
                        tokens_fed_by_two_or_more=sum(1 for n in count.values() if n > 1),
                        fed_wrong_by_truth=sum(1 for r in fed if r["truth"] and r[arm] != r["truth"]),
                        fed_unjudged=sum(1 for r in fed if not r["truth"]),
                        differs_from_exact=sum(1 for r in rows if r[arm] != r["exact"]),
                        targets=len(targets), targets_padded=len(padded_t),
                        padded_targets=" ".join(sorted(r["symbol"] for r in padded_t)),
                        perturbed_cells_target_padded=sum(int(r["cells"]) for r in padded_t)))
    return out


def targets_table(rows, half=""):
    return [dict(target=r["symbol"], fold=half, gene_id=r["gene_id"], cells=r["cells"], truth=r["truth"],
                 exact=r["exact"], read=r["read"], read_from=r["read_from"],
                 padded_exact="yes" if not r["exact"] else "no", padded_read="yes" if not r["read"] else "no")
            for r in sorted(rows, key=lambda r: r["symbol"]) if r["target"] == "yes"]


def splits_table(rows, splits):
    """Per split seed: the test conditions, and those whose target the `exact` arm pads."""
    padded = {r["symbol"] for r in rows if r["target"] == "yes" and not r["exact"]}
    out = []
    for seed in sorted({s["seed"] for s in splits}, key=int):
        test = [s for s in splits if s["seed"] == seed and s["set"] == "test"]
        hit = sorted(s["target"] for s in test if s["target"] in padded)
        out.append(dict(seed=seed, test_conditions=len(test), test_conditions_target_padded_exact=len(hit),
                        padded_targets_in_test=" ".join(hit), padded_targets=len(padded)))
    return out


def sealed(arm):
    """Whether the held-out rows of `arm` are sealed (`composed.sealed`): the arm `read` reads IDTrack's answers."""
    return CO.sealed(ROUTE_SOURCES, arm)


def write_tables(L, label, rows, splits, half):
    """The arms' tables under `derived/tables/<label>/`, by the screen's half `half`; returns the published rows of
    `finetune_inputs.tsv`."""
    from idtrack_reproducibility.experiments.uc_models import portal as PO

    pub = PO.write_halves(L.derived("tables", label, "finetune_inputs.tsv"), inputs(rows, half),
                          lambda r: sealed(r["arm"]))
    PO.write_halves(L.derived("tables", label, "finetune_inputs_targets.tsv"), targets_table(rows, half),
                    lambda r: True, blank=lambda c: c in READ_COLUMNS)
    _write(L.derived("tables", label, "finetune_splits.tsv"), splits_table(rows, splits))
    return pub


def run(L, label):
    from idtrack_reproducibility.experiments.uc_models import perturb as PT

    genes = _tsv(L.derived("tables", label, "perturb_genes.tsv.gz"))
    conditions = _tsv(L.derived("perturb", "conditions.tsv"))
    rows = build(genes, conditions)
    _write(L.derived("finetune", label, "arms.tsv"), rows)
    for r in write_tables(L, label, rows, _tsv(L.derived("finetune", "splits.tsv")), LY.fold_of(PT.UNIT)):
        print(r)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap)
    ap.add_argument("--label", required=True, help="IDTrack's version label of the answers read")
    a = ap.parse_args(argv)
    run(LY.from_args(a), a.label)


if __name__ == "__main__":
    main()
