"""The place instrument: the benchmark's own, used as a library (family D1's `Locus`: the old gene's merged exons,
through Ensembl's chain files where the assembly changed, against the gene models of the target release by exon
bases shared on the strand, with D1's classes and thresholds).

Gene models (merged exons per gene, from the main GTF) are read from the truth store where it holds the release
(`truth/<organism>/exons/<release>.tsv.gz`); otherwise from the experiment's own table made the same way from the
stored GTF (`derived/<organism>/exons/<release>.tsv.gz`, family D's `fetch_exons.models`).
"""
import os

from idtrack_reproducibility.experiments.sequence import ensembl as E
from idtrack_reproducibility.experiments.sequence import fetch as F
from idtrack_reproducibility.experiments.sequence import store as S
from idtrack_reproducibility.families.d import fetch_exons as FX
from idtrack_reproducibility.families.d import gen_d1 as D1
from idtrack_reproducibility.harness import assembly_map as AM
from idtrack_reproducibility.harness import harness_lib as H

EXON_COLUMNS = ["gene_id", "gene_version", "gene_name", "gene_biotype", "seqname", "strand", "start", "end", "bases",
                "exons", "places"]


def derived_exons(org, rel):
    return os.path.join(S.root(), "derived", org, "exons", f"{rel}.tsv.gz")


def exon_table(org, rel):
    """The path of the gene models of a release: the truth store's, else the experiment's (made from the stored GTF
    when missing; the GTF must have been fetched)."""
    p = F.truth_exons(org, rel)
    if p:
        return p
    out = derived_exons(org, rel)
    if not os.path.exists(out):
        address, _ = E.gtf_file(org, rel)
        gtf = S.local(address)
        if address.replace(S.HOST, "") not in S.read_index():
            raise SystemExit(f"{org} {rel}: the GTF {address} is not in the store; fetch it first")
        os.makedirs(os.path.dirname(out), exist_ok=True)
        H.write_tsv_gz(out, EXON_COLUMNS, FX.models(gtf))
    return out


def models(org, rel):
    return D1.Models(org, rel, path=exon_table(org, rel))


class Place(D1.Locus):
    """D1's place of a gene of a source release at a target release, with the experiment's gene models."""

    def __init__(self, org, target, target_models=None):  # noqa: D107 (D1.Locus.__init__, the experiment's models)
        self.org, self.T = org, target
        self.asm = H.gtf_assemblies(org)
        self.target = target_models or models(org, target)
        self.models = {}
        self.mapper = AM.Mapper(org)
        self.cache = {}

    def source(self, rel):
        if rel not in self.models:
            self.models[rel] = models(self.org, rel)
        return self.models[rel]
