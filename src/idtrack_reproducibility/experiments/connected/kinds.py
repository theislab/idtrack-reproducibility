"""The bound of the claim: of the identifier strings in public tables of different data types, the share of a kind
the graph holds at all.

Every string of a table's identifier column is classed by the schemes' own patterns (``KINDS``, in order; a string
``SYMBOL (GeneID)``, as DepMap writes its columns, is two strings, and GEO's ``///`` separates several), then looked up
as a node of the released graph (exact string; a kind the graph holds may still be absent from it). The strings
themselves are stored per table (``derived/kinds/strings_<table>.tsv.gz``), so that a gain measured on the census can
be weighted by what real tables hold. The counts (``derived/kinds/kinds.tsv``) are published over every string of
both halves of the fold, with the graph as the instrument (``steps.INSTRUMENT``).

    python -m idtrack_reproducibility.experiments.connected.kinds <human graph.npz>   (needs IDTrack, to read the graph)
"""
import os
import re
import sys

import pandas as pd

from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import store

# (kind, pattern, held by the graph); the first that matches decides
KINDS = (
    ("ensembl_gene_id", r"^ENS[A-Z]*G\d{11}(\.\d+)?$", True),
    ("ensembl_transcript_id", r"^ENS[A-Z]*T\d{11}(\.\d+)?$", True),
    ("ensembl_protein_id", r"^ENS[A-Z]*P\d{11}(\.\d+)?$", True),
    ("uniprot_isoform", r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})-\d+$", False),
    ("uniprot_accession", r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})$", True),
    ("refseq_accession", r"^(NM|NR|XM|XR|NP|XP)_\d+(\.\d+)?$", True),
    ("hgnc_id", r"^HGNC:\d+$", False),
    ("mirbase_mature", r"^MIMAT\d+$", False),
    ("rnacentral", r"^URS[0-9A-F]{10}(_\d+)?$", False),
    ("affymetrix_probe_set", r"^\d+(_[a-z]+)*_at$|^AFFX-", False),
    ("ncbi_gene_id", r"^\d+$", True),
    ("symbol_like", r"^[A-Za-z][A-Za-z0-9\-\.@]*$", True),
)


def kind_of(s):
    for name, pat, held in KINDS:
        if re.match(pat, s):
            return name, held
    return "other", False


def tables():
    """{table: list of strings of its identifier column}, from the store."""
    out = {}
    p = pd.read_csv(store.stored("ccle/gygi/protein_quant_current_normalized.csv.gz"), usecols=["Uniprot_Acc",
                                                                                                 "Gene_Symbol"])
    out["ccle_proteomics_accession"] = p.Uniprot_Acc.dropna().astype(str).tolist()
    out["ccle_proteomics_symbol"] = p.Gene_Symbol.dropna().astype(str).tolist()
    with open(store.stored("ccle/depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv")) as fh:
        cols = fh.readline().rstrip("\n").split(",")[1:]
    out["depmap_rna_columns"] = [x for c in cols for x in split_composite(c)]
    g = pd.read_csv(store.stored("ccle/depmap_24q4/AvanaGuideMap.csv"), usecols=["Gene"])
    out["depmap_guides_gene"] = [x for c in g.Gene.dropna().astype(str) for x in split_composite(c)]
    rows = []
    with C.open_text(store.stored("geo/GPL570/GPL570.annot.gz")) as fh:
        head = None
        for line in fh:
            if line.startswith(("#", "!", "^")):
                continue
            f = line.rstrip("\n").split("\t")
            if head is None:
                head = f
                continue
            rows.append(dict(zip(head, f)))
    out["gpl570_probe_id"] = [r["ID"] for r in rows]
    out["gpl570_gene_symbol"] = [x for r in rows for x in r.get("Gene symbol", "").split("///") if x]
    out["gpl570_gene_id"] = [x for r in rows for x in r.get("Gene ID", "").split("///") if x]
    return out


def split_composite(c):
    m = re.match(r"^(.*) \((\d+)\)$", c)
    return [m.group(1), m.group(2)] if m else [c]


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    from idtrack import API

    graph = API.load(argv[0]).graph
    rows = []
    for table, strings in tables().items():
        df = pd.DataFrame({"string": strings})
        df["kind"], df["held_kind"] = zip(*[kind_of(s) for s in df.string])
        df["in_graph"] = [graph.has_node(s) for s in df.string]
        C.write_tsv(df, os.path.join(C.derived_dir("kinds"), f"strings_{table}.tsv.gz"))
        for (k, h), part in df.groupby(["kind", "held_kind"]):
            rows.append(dict(table=table, kind=k, held_kind=h, strings=len(part), in_graph=int(part.in_graph.sum())))
    out = pd.DataFrame(rows)
    C.write_tsv(out, os.path.join(C.derived_dir("kinds"), "kinds.tsv"))
    tot = out.groupby("table").agg(strings=("strings", "sum"))
    tot["held_kind"] = out[out.held_kind].groupby("table").strings.sum()
    tot["in_graph"] = out.groupby("table").in_graph.sum()
    tot = tot.fillna(0)
    tot["held_share"] = tot.held_kind / tot.strings
    tot["in_graph_share"] = tot.in_graph / tot.strings
    pd.set_option("display.width", 200)
    print(out.to_string(index=False))
    print(tot.to_string())


if __name__ == "__main__":
    main()
