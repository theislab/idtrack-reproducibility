"""Ensembl's gene tables of every release read once into compact presence tables (no graph, no IDTrack): the pairs of a
gene id and its name at each release, each name's genes at each release, each gene's place.

    python -m idtrack_reproducibility.experiments.uc_lists.tables --organism homo_sapiens
    python -m idtrack_reproducibility.experiments.uc_lists.tables --organism homo_sapiens --gencode

Reads `<truth>/<organism>/gtf/genes_<r>.tsv.gz` for releases 48 to the target release (`target.py`) and
writes
`<experiments>/uc_lists/derived/tables/<organism>/`:

- `pairs.tsv.gz`: gene_id, name, mask (hexadecimal; bit i = release 48 + i): the releases whose table gives the gene
  that name;
- `genes.tsv.gz`: gene_id, mask, primary mask (on a chromosome or a scaffold of the primary assembly), and at its
  last release its name, biotype, sequence, start, end, strand;
- `meta.json`: the releases and the sha256 of every file read;
- with `--gencode`: `gencode/<Ensembl release>.tsv.gz`, the names of GENCODE's GTF of that release (`build_gencode`).
"""
import argparse
import collections
import gzip
import json
import os

from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.target import TARGET

FIRST, LAST = 48, TARGET
CHROMOSOMES = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}


def primary(seqname):
    s = str(seqname)
    return s in CHROMOSOMES or s.startswith(("GL", "KI", "JH")) or "random" in s or s.startswith("Un")


def build(organism):
    truth = D.truth()
    pairs = collections.defaultdict(int)
    genes = {}
    files = {}
    for r in range(FIRST, LAST + 1):
        p = os.path.join(truth, organism, "gtf", f"genes_{r}.tsv.gz")
        files[os.path.relpath(p, truth)] = D.checksum(p)
        bit = 1 << (r - FIRST)
        with gzip.open(p, "rt") as fh:
            head = fh.readline().rstrip("\n").split("\t")
            ix = {c: i for i, c in enumerate(head)}
            for line in fh:
                f = line.rstrip("\n").split("\t")
                gid, name = f[ix["gene_id"]], f[ix["gene_name"]]
                g = genes.get(gid)
                if g is None:
                    g = genes[gid] = {"mask": 0, "primary": 0}
                g["mask"] |= bit
                if primary(f[ix["seqname"]]):
                    g["primary"] |= bit
                g.update(last=r, name=name, biotype=f[ix["gene_biotype"]], seqname=f[ix["seqname"]],
                         start=f[ix["start"]], end=f[ix["end"]], strand=f[ix["strand"]])
                if name:
                    pairs[(gid, name)] |= bit
        print(organism, r, len(genes), flush=True)
    out = D.derived("tables", organism)
    with gzip.open(os.path.join(out, "pairs.tsv.gz.part"), "wt") as fh:
        fh.write("gene_id\tname\tmask\n")
        for (gid, name), m in sorted(pairs.items()):
            fh.write(f"{gid}\t{name}\t{m:x}\n")
    os.replace(os.path.join(out, "pairs.tsv.gz.part"), os.path.join(out, "pairs.tsv.gz"))
    cols = ["gene_id", "mask", "primary", "last", "name", "biotype", "seqname", "start", "end", "strand"]
    with gzip.open(os.path.join(out, "genes.tsv.gz.part"), "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for gid in sorted(genes):
            g = genes[gid]
            fh.write("\t".join([gid, f"{g['mask']:x}", f"{g['primary']:x}"] + [str(g[c]) for c in cols[3:]]) + "\n")
    os.replace(os.path.join(out, "genes.tsv.gz.part"), os.path.join(out, "genes.tsv.gz"))
    with open(os.path.join(out, "meta.json"), "w") as fh:
        json.dump(dict(organism=organism, first=FIRST, last=LAST, files=files), fh, indent=1, sort_keys=True)
    return out


GENCODE_ADDRESS = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_{folder}/release_{v}/gencode.v{v}.annotation.gtf.gz"


def gencode_releases(organism):
    """{Ensembl release: GENCODE release} from GENCODE's own table (the survey's `stated.tsv`, rows `gencode`)."""
    from idtrack_reproducibility.experiments.survey import stated
    path = os.path.join(os.path.dirname(stated.__file__), "stated.tsv")
    out = {}
    for r in D.read_tsv(path):
        if r["kind"] == "gencode" and r["organism"] == organism:
            out[int(r["ensembl_release"])] = r["key"]
    return out


def build_gencode(organism):
    """`gencode/<Ensembl release>.tsv.gz` (gene_id, name) from every GENCODE GTF of the store: GENCODE names the genes
    Ensembl's own GTF leaves unnamed from release 98 on (by clone or accession), as the vendor's references since
    2020-A and the largest portal's pins do. The copies on Y's pseudoautosomal region (`_PAR_Y`) are left out."""
    from idtrack_reproducibility.experiments.uc_lists import store as S
    folder = "human" if organism == "homo_sapiens" else "mouse"
    out_dir = D.derived("tables", organism, "gencode")
    done = []
    for rel, v in sorted(gencode_releases(organism).items()):
        address = GENCODE_ADDRESS.format(folder=folder, v=v)
        if not S.have(address):
            continue
        dest = os.path.join(out_dir, f"{rel}.tsv.gz")
        rows = []
        with gzip.open(S.local(address), "rt") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.split("\t", 9)
                if len(f) < 9 or f[2] != "gene":
                    continue
                attrs = dict((k, v.strip('"')) for k, v in (a.strip().split(" ", 1) for a in f[8].strip().rstrip(";").split(";") if a.strip()))
                gid = attrs["gene_id"]
                if gid.endswith("_PAR_Y"):
                    continue
                rows.append(dict(gene_id=gid.split(".")[0], name=attrs.get("gene_name", "")))
        D.write_tsv(dest, rows, ["gene_id", "name"])
        done.append(rel)
        print(organism, "gencode", v, "->", rel, len(rows), flush=True)
    return done


class Tables:
    """The presence tables of one organism, loaded: `pair_mask[(gid, name)]`, `gene_mask[gid]`, `primary[gid]`,
    `names_at(r)` ({name: [gene ids]} of release r), `genes[gid]` (the last release's row)."""

    def __init__(self, organism):
        folder = D.derived("tables", organism)
        self.organism = organism
        self.pair_mask = {}
        self.by_name = collections.defaultdict(list)
        self.by_gene = collections.defaultdict(list)
        with gzip.open(os.path.join(folder, "pairs.tsv.gz"), "rt") as fh:
            fh.readline()
            for line in fh:
                gid, name, m = line.rstrip("\n").split("\t")
                m = int(m, 16)
                self.pair_mask[(gid, name)] = m
                self.by_name[name].append((gid, m))
                self.by_gene[gid].append((name, m))
        self.genes = {r["gene_id"]: r for r in D.read_tsv(os.path.join(folder, "genes.tsv.gz"))}
        self.gene_mask = {g: int(r["mask"], 16) for g, r in self.genes.items()}
        self.primary = {g: int(r["primary"], 16) for g, r in self.genes.items()}
        self._gencode = {}
        self.gencode_folder = os.path.join(folder, "gencode")

    def gencode(self, release):
        """{name: set of gene ids} of GENCODE's GTF of the release, or None when the store holds none for it."""
        if release not in self._gencode:
            p = os.path.join(self.gencode_folder, f"{release}.tsv.gz")
            if os.path.exists(p):
                names = collections.defaultdict(set)
                for r in D.read_tsv(p):
                    if r["name"]:
                        names[r["name"]].add(r["gene_id"])
                self._gencode[release] = names
            else:
                self._gencode[release] = None
        return self._gencode[release]

    def has_gencode(self, release):
        return os.path.exists(os.path.join(self.gencode_folder, f"{release}.tsv.gz"))

    @staticmethod
    def bit(release):
        return 1 << (release - FIRST)

    def has(self, gid, release):
        return bool(self.gene_mask.get(gid, 0) & self.bit(release))

    def genes_named(self, name, release, primary=False):
        """The genes a release's table gives the name; with `primary`, those on the primary assembly only (Ensembl's
        GTF of a release, as a reader downloads it, holds the chromosomes and scaffolds, not the patches and
        haplotypes of its `chr_patch_hapl_scaff` file)."""
        b = self.bit(release)
        return sorted(g for g, m in self.by_name.get(name, ()) if m & b and (not primary or self.primary.get(g, 0) & b))

    def name_of(self, gid, release):
        """The gene's name at a release ('' when the table names it not or lists it not)."""
        b = self.bit(release)
        for n, m in self.by_gene.get(gid, ()):
            if m & b:
                return n
        return ""

    def releases(self):
        return list(range(FIRST, LAST + 1))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--organism", default="homo_sapiens", choices=D.ORGANISMS)
    ap.add_argument("--gencode", action="store_true", help="only the names of GENCODE's GTFs of the store")
    a = ap.parse_args(argv)
    print(build_gencode(a.organism) if a.gencode else build(a.organism))


if __name__ == "__main__":
    main()
