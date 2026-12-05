"""The gene models of one release, read from its stored GTF file: genes, transcripts and their exons.

`derived/<organism>/models_<release>.parquet` (one row per transcript: gene id, transcript id, transcript biotype,
sequence, strand, exons as `start-end` pairs in order of position, 1-based and inclusive) and
`derived/<organism>/genes_<release>.parquet` (one row per gene: id, version, name, biotype, sequence, start, end,
strand). Both are rebuilt from the store whenever they are missing; nothing here reads the network.

    python -m idtrack_reproducibility.experiments.rebuild.models --organism homo_sapiens --releases 76-<target>
"""
import argparse
import gzip
import os
import re

from idtrack_reproducibility.experiments.rebuild import store as S

ATTR = re.compile(r'(\S+) "([^"]*)"')


def gtf_path(organism, release):
    """The stored GTF file of a release (the store's `ok` row), or None."""
    for path, row in S.read_index().items():
        if path.startswith(f"release-{release}/gtf/{organism}/") and path.endswith(".gtf.gz"):
            return os.path.join(S.raw_dir(), path)
    return None


def derived(organism):
    d = os.path.join(S.root(), "derived", organism)
    os.makedirs(d, exist_ok=True)
    return d


def parse(path):
    """(genes, transcripts) of a GTF file: {gene: row}, {transcript: row with its exons}."""
    genes, tx = {}, {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t", 8)
            if len(f) < 9:
                continue
            kind = f[2]
            if kind not in ("gene", "transcript", "exon"):
                continue
            a = dict(ATTR.findall(f[8]))
            gid = a.get("gene_id")
            if not gid:
                continue
            s, e = int(f[3]), int(f[4])
            if kind == "gene" or gid not in genes:
                g = genes.get(gid)
                if g is None or kind == "gene":
                    genes[gid] = dict(gene_id=gid, gene_version=a.get("gene_version", ""), gene_name=a.get("gene_name", ""),
                                      gene_biotype=a.get("gene_biotype", a.get("gene_type", "")), seqname=f[0],
                                      start=s if kind == "gene" else (g or {}).get("start", s),
                                      end=e if kind == "gene" else (g or {}).get("end", e), strand=f[6],
                                      gene_line=kind == "gene")
            g = genes[gid]
            if not g["gene_line"]:
                g["start"], g["end"] = min(g["start"], s), max(g["end"], e)
            if kind == "gene":
                continue
            tid = a.get("transcript_id")
            if not tid:
                continue
            t = tx.get(tid)
            if t is None:
                t = tx[tid] = dict(transcript_id=tid, gene_id=gid, transcript_biotype=a.get("transcript_biotype", a.get("transcript_type", "")),
                                   seqname=f[0], strand=f[6], exons=[])
            if kind == "exon":
                t["exons"].append((s, e))
    return genes, tx


def build(organism, release, force=False):
    """Write the release's two tables from its stored GTF; returns their paths (None where no GTF is stored)."""
    import pandas as pd

    d = derived(organism)
    pg, pt = os.path.join(d, f"genes_{release}.parquet"), os.path.join(d, f"models_{release}.parquet")
    if os.path.exists(pg) and os.path.exists(pt) and not force:
        return pg, pt
    path = gtf_path(organism, release)
    if path is None:
        return None, None
    genes, tx = parse(path)
    rows = []
    for t in tx.values():
        ex = sorted(set(t["exons"]))
        rows.append(dict(transcript_id=t["transcript_id"], gene_id=t["gene_id"], transcript_biotype=t["transcript_biotype"],
                         seqname=t["seqname"], strand=t["strand"], exons=",".join(f"{s}-{e}" for s, e in ex)))
    pd.DataFrame(list(genes.values())).to_parquet(pg + ".tmp", index=False)
    pd.DataFrame(rows).to_parquet(pt + ".tmp", index=False)
    os.replace(pg + ".tmp", pg)
    os.replace(pt + ".tmp", pt)
    return pg, pt


def load(organism, release):
    """(genes, transcripts) as data frames of the release (built if missing)."""
    import pandas as pd

    pg, pt = build(organism, release)
    if pg is None:
        return None, None
    return pd.read_parquet(pg), pd.read_parquet(pt)


def main(argv=None):
    from idtrack_reproducibility.experiments.rebuild.fetch import releases

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--releases", required=True)
    ap.add_argument("--force", action="store_true")
    a = ap.parse_args(argv)
    for r in releases(a.releases):
        print(a.organism, r, build(a.organism, r, a.force), flush=True)


if __name__ == "__main__":
    main()
