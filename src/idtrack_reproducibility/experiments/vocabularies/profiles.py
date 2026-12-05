"""Presence of every gene id, symbol, versioned id and protein id at every release, from the GTF tables of the truth
store (no graph, no IDTrack): the instrument of the overlap dating.

    python -m idtrack_reproducibility.experiments.vocabularies.profiles --truth <truth dir> --data <data root> \
        --organism homo_sapiens

Reads `<truth>/<organism>/gtf/genes_<r>.tsv.gz` and `tx_<r>.tsv.gz` for the releases of `design.toml` (from the first
to the target release) and writes `<data>/experiments/vocabularies/derived/presence/<organism>/`:

- `genes.tsv.gz`: gene_id, the releases where it is listed (`mask`, a hexadecimal bit mask, bit i = release first+i),
  where it is on a chromosome, a scaffold or an alternative sequence (`chrom`, `scaffold`, `alt`), its first and last
  release, and at its last release its biotype, name, sequence, start, end, strand;
- `names.tsv.gz`, `vids.tsv.gz`, `proteins.tsv.gz`: a symbol, `id.version` or protein id and its mask;
- `meta.json`: the releases, the files read with their sha256.

The sequence class of a gene at a release comes from its sequence name (`seq_class`): the tables' own `region` column
reads "primary" for every gene up to release 75, so it does not tell haplotypes apart there.
"""
import argparse
import gzip
import hashlib
import json
import os

import pandas as pd

from idtrack_reproducibility.experiments.vocabularies import roster

CHROMOSOMES = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}


def seq_class(seqname):
    """chromosome, scaffold (unplaced or unlocalised contigs) or alt (patches and alternative haplotypes)."""
    s = str(seqname)
    if s in CHROMOSOMES:
        return "chromosome"
    if s.startswith(("GL", "KI", "JH", "NT_", "AADN", "AAEX")) or "random" in s or s.startswith("Un"):
        return "scaffold"
    return "alt"


def releases_of(organism, design=None):
    d = design or roster.design()
    first = d["releases"]["human_first" if organism == "homo_sapiens" else "mouse_first"]
    return list(range(first, d["releases"]["last"] + 1))


def mask_releases(mask, first):
    out, i = [], 0
    while mask:
        if mask & 1:
            out.append(first + i)
        mask >>= 1
        i += 1
    return out


def _sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def build(truth, data, organism):
    rels = releases_of(organism)
    first = rels[0]
    genes, names, vids, prots = {}, {}, {}, {}
    files = {}
    for i, r in enumerate(rels):
        bit = 1 << i
        gp = os.path.join(truth, organism, "gtf", f"genes_{r}.tsv.gz")
        files[os.path.relpath(gp, truth)] = _sha(gp)
        g = pd.read_csv(gp, sep="\t", dtype=str, keep_default_na=False)
        for gid, ver, name, bt, seq, st, en, strand in zip(g.gene_id, g.gene_version, g.gene_name, g.gene_biotype,
                                                            g.seqname, g.start, g.end, g.strand):
            rec = genes.get(gid)
            if rec is None:
                rec = genes[gid] = {"mask": 0, "chrom": 0, "scaffold": 0, "alt": 0, "first": r}
            rec["mask"] |= bit
            rec[{"chromosome": "chrom"}.get(seq_class(seq), seq_class(seq))] |= bit
            rec.update(last=r, biotype=bt, name=name, seqname=seq, start=st, end=en, strand=strand)
            if name:
                names[name] = names.get(name, 0) | bit
            if ver:
                vids[f"{gid}.{ver}"] = vids.get(f"{gid}.{ver}", 0) | bit
        tp = os.path.join(truth, organism, "gtf", f"tx_{r}.tsv.gz")
        if os.path.exists(tp):
            files[os.path.relpath(tp, truth)] = _sha(tp)
            t = pd.read_csv(tp, sep="\t", dtype=str, keep_default_na=False, usecols=["protein_id", "gene_id"])
            for pid in set(t.protein_id):
                if pid:
                    prots[pid] = prots.get(pid, 0) | bit
        print(organism, r, len(genes), flush=True)
    out = os.path.join(data, "experiments", "vocabularies", "derived", "presence", organism)
    os.makedirs(out, exist_ok=True)
    cols = ["gene_id", "mask", "chrom", "scaffold", "alt", "first", "last", "biotype", "name", "seqname", "start", "end",
            "strand"]
    with gzip.open(os.path.join(out, "genes.tsv.gz"), "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for gid in sorted(genes):
            rec = genes[gid]
            fh.write("\t".join([gid] + [format(rec[c], "x") for c in ("mask", "chrom", "scaffold", "alt")]
                               + [str(rec[c]) for c in cols[5:]]) + "\n")
    for fname, table in (("names", names), ("vids", vids), ("proteins", prots)):
        with gzip.open(os.path.join(out, f"{fname}.tsv.gz"), "wt") as fh:
            fh.write("key\tmask\n")
            for k in sorted(table):
                fh.write(f"{k}\t{table[k]:x}\n")
    with open(os.path.join(out, "meta.json"), "w") as fh:
        json.dump({"organism": organism, "releases": rels, "files": files}, fh, indent=1, sort_keys=True)
    return out


class Presence:
    """The presence tables of one organism, loaded."""

    def __init__(self, data, organism):
        folder = os.path.join(data, "experiments", "vocabularies", "derived", "presence", organism)
        with open(os.path.join(folder, "meta.json")) as fh:
            self.meta = json.load(fh)
        self.releases = self.meta["releases"]
        self.first = self.releases[0]
        g = pd.read_csv(os.path.join(folder, "genes.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
        self.genes = {row.gene_id: row for row in g.itertuples(index=False)}
        self.gene_mask = {k: int(v.mask, 16) for k, v in self.genes.items()}
        self.tables = {"gene_id": self.gene_mask}
        for fname, key in (("names", "symbol"), ("vids", "versioned_gene_id"), ("proteins", "protein_id")):
            t = pd.read_csv(os.path.join(folder, f"{fname}.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
            self.tables[key] = dict(zip(t.key, (int(m, 16) for m in t["mask"])))

    def mask(self, kind, token):
        return self.tables[kind].get(token, 0)

    def bit(self, release):
        return 1 << (release - self.first)

    def seqmask(self, gene_id, cls):
        rec = self.genes.get(gene_id)
        return int(getattr(rec, cls), 16) if rec is not None else 0


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--truth", required=True)
    ap.add_argument("--data", required=True)
    ap.add_argument("--organism", default="homo_sapiens")
    a = ap.parse_args(argv)
    print(build(a.truth, a.data, a.organism))


if __name__ == "__main__":
    main()
