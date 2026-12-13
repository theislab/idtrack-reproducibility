"""Independent truth table of the recount experiment, from the stored molecule tables (no code of the benchmark).

For one library and one pair of releases (a, b): the molecules of the called cells of a's alignment (cells.tsv of a's
assembly) that a gives to exactly one gene, counted by what b gives the same molecule (same key = barcode index and
molecular identifier): one gene (its id), 'several', 'none', or 'unaligned' (absent from b's table). Also, per gene of
a, the number of called cells holding at least one of its molecules, and the number of called cells with any molecule.

Reads, in the data root: experiments/recount/molecules/<library>/<assembly>/exon50/<release>.parquet (both releases)
and molecules/<library>/<assembly_a>/cells.tsv (the called cells); and, to compare, the stored truth table
experiments/recount/truth/<library>/exon50/<a>_<b>/table.parquet.

Writes <out>/<library>/<a>_<b>/long.tsv.gz (a_gene, b, molecules), cells.tsv.gz (a_gene, cells_detected), meta.json,
and compares long.tsv with the stored table.parquet (exact; rows_differing in meta.json, and differ_head.tsv when any
row differs).

Usage: python truth_from_molecules.py <library> <assembly_a> <a> <assembly_b> <b> <out>
(the recomputation's steps give <out> = mine, inside the group's output folder; every human library is run at the
pairs 93 GRCh38 -> 116 GRCh38 and 75 GRCh37 -> 116 GRCh38)
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
import pyarrow.dataset as ds

from common import DATA

ROOT = f"{DATA}/experiments/recount"
SHIFT = 30  # key = barcode index << 30 | molecular identifier code (docs/experiments/recount.md, "Molecules")
CELLS_AT_ONCE = 300


def read(path, lo, hi):
    f = (ds.field("key") >= (int(lo) << SHIFT)) & (ds.field("key") < (int(hi) << SHIFT))
    t = ds.dataset(path).to_table(columns=["key", "status", "genes"], filter=f)
    return t.to_pandas()


def main(lib, asm_a, a, asm_b, b, out):
    t0 = time.time()
    pa = f"{ROOT}/molecules/{lib}/{asm_a}/exon50/{a}.parquet"
    pb = f"{ROOT}/molecules/{lib}/{asm_b}/exon50/{b}.parquet"
    cells = np.sort(pd.read_csv(f"{ROOT}/molecules/{lib}/{asm_a}/cells.tsv", sep="\t")["barcode_index"].to_numpy())
    long_parts, det_parts = [], []
    cells_with_mol = 0
    n_mol = 0
    fate = dict(a_one=0, a_several=0, a_none=0)
    for i in range(0, len(cells), CELLS_AT_ONCE):
        part = cells[i:i + CELLS_AT_ONCE]
        A = read(pa, part[0], part[-1] + 1)
        A = A[np.isin(A["key"].to_numpy() >> SHIFT, part)]
        n_mol += len(A)
        cells_with_mol += len(np.unique(A["key"].to_numpy() >> SHIFT))
        for s in ("one", "several", "none"):
            fate[f"a_{s}"] += int((A["status"] == s).sum())
        A = A[A["status"] == "one"]
        B = read(pb, part[0], part[-1] + 1)
        if B["key"].duplicated().any():
            raise SystemExit("duplicate molecule keys in b")
        m = A.merge(B, on="key", how="left", suffixes=("_a", "_b"))
        sb = m["status_b"].to_numpy(dtype=object)
        gb = m["genes_b"].to_numpy(dtype=object)
        outcome = np.where(pd.isna(sb), "unaligned", np.where(sb == "one", gb, np.where(sb == "several", "several",
                                                                                         "none")))
        bad = ~pd.isna(sb) & ~np.isin(sb, ["one", "several", "none"])
        if bad.any():
            raise SystemExit(f"unknown status at b: {set(sb[bad])}")
        if (m["genes_a"].str.contains(";")).any():
            raise SystemExit("a 'one' molecule with several genes")
        x = pd.DataFrame({"a_gene": m["genes_a"].to_numpy(), "b": outcome})
        long_parts.append(x.groupby(["a_gene", "b"]).size().rename("molecules").reset_index())
        c = pd.DataFrame({"a_gene": m["genes_a"].to_numpy(), "cell": m["key"].to_numpy() >> SHIFT}).drop_duplicates()
        det_parts.append(c.groupby("a_gene").size().rename("cells_detected"))
        print(f"{i + len(part)}/{len(cells)} cells, {time.time() - t0:.0f} s", flush=True)
    long = pd.concat(long_parts).groupby(["a_gene", "b"], sort=True)["molecules"].sum().reset_index()
    det = pd.concat(det_parts).groupby(level=0).sum().rename("cells_detected").reset_index()
    od = os.path.join(out, lib, f"{a}_{b}")
    os.makedirs(od, exist_ok=True)
    long.to_csv(os.path.join(od, "long.tsv.gz"), sep="\t", index=False)
    det.to_csv(os.path.join(od, "cells.tsv.gz"), sep="\t", index=False)
    # compare with the stored truth table
    stored = pd.read_parquet(f"{ROOT}/truth/{lib}/exon50/{a}_{b}/table.parquet")[["a_gene", "b", "molecules"]]
    mm = long.merge(stored, on=["a_gene", "b"], how="outer", suffixes=("_mine", "_stored"), indicator=True)
    differ = mm[(mm["_merge"] != "both") | (mm["molecules_mine"] != mm["molecules_stored"])]
    meta = dict(library=lib, a=a, b=b, assembly_a=asm_a, assembly_b=asm_b, cells=int(len(cells)),
                cells_with_molecules=int(cells_with_mol), molecules=int(n_mol), **fate,
                rows_mine=int(len(long)), rows_stored=int(len(stored)), rows_differing=int(len(differ)),
                molecules_mine=int(long["molecules"].sum()), molecules_stored=int(stored["molecules"].sum()),
                seconds=round(time.time() - t0, 1))
    with open(os.path.join(od, "meta.json"), "w") as fh:
        json.dump(meta, fh, indent=1)
    if len(differ):
        differ.head(200).to_csv(os.path.join(od, "differ_head.tsv"), sep="\t", index=False)
    print(json.dumps(meta))


if __name__ == "__main__":
    lib, asm_a, a, asm_b, b, out = sys.argv[1:7]
    main(lib, asm_a, int(a), asm_b, int(b), out)
