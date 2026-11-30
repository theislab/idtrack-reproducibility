"""The protein groups of the deposits' tables (MaxQuant's `proteinGroups.txt`), as the task `proteomes` reads them.

A group is a row of the table without the decoys (`Reverse`, `REV_`), the contaminants (`Potential contaminant`,
`Contaminant`, `CON_`); its members are its `Majority protein IDs` (else `Protein IDs`) in their order, the first being
the leading accession; its name is the first of its `Gene names`, else the `GN=` of its first FASTA header.
"""
import os
import re

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.proteomes import sequence as SQ

TASK = "proteomes"
COLUMNS = {"majority protein ids", "protein ids", "gene names", "fasta headers", "reverse", "potential contaminant",
           "contaminant"}


def read_groups(path):
    """[(leading accession, name, members)] of one table."""
    df = pd.read_csv(path, sep="\t", dtype=str, low_memory=False, keep_default_na=False,
                     usecols=lambda c: c.lower() in COLUMNS)
    cols = {c.lower(): c for c in df.columns}
    ids = cols.get("majority protein ids") or cols.get("protein ids")
    if ids is None:
        return []
    keep = pd.Series(True, index=df.index)
    for c in ("reverse", "potential contaminant", "contaminant"):
        if c in cols:
            keep &= df[cols[c]] != "+"
    out = []
    gn, fh = cols.get("gene names"), cols.get("fasta headers")
    for _, r in df[keep].iterrows():
        members = [x for x in r[ids].split(";") if x and not x.upper().startswith(("REV_", "CON_"))]
        if not members:
            continue
        name = r[gn].split(";")[0] if gn else ""
        if not name and fh:
            m = re.search(r"GN=(\S+)", r[fh])
            name = m.group(1) if m else ""
        out.append((members[0], name, members))
    return out


def deposits():
    return C.read_tsv(C.tables(TASK, "deposits.tsv"))


def tables(deps=None):
    """[(organism, deposit, table name, path)] of every table of the chosen deposits."""
    deps = deposits() if deps is None else deps
    out = []
    for org, dep, tabs in zip(deps["organism"], deps["deposit"], deps["tables"]):
        for t in [x for x in tabs.split("|") if x]:
            out.append((org, dep, t, C.raw(TASK, t)))
    return out


def unisave_dirs():
    return [C.raw(TASK, "unisave"), C.other_store("connected", "raw", "uniprot", "unisave")]


def deleted_without_sequence(deps):
    """The entries of leading accessions UniProt deleted that no stored UniSave response holds."""
    need = set()
    by_org = {}
    for org, _dep, _t, path in tables(deps):
        by_org.setdefault(org, set()).update(SQ.entry(lead) for lead, _, _ in read_groups(path))
    for org, wanted in by_org.items():
        up = SQ.Uniprot(org, wanted, SQ.uniprot_current_file(TASK, org), unisave_dirs())
        for e in wanted:
            if up.sequence(e)[1] == "deleted_no_sequence":
                need.add(e)
    return need
