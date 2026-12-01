"""What the reference reads of the stored truths: the names of the recount experiment's pairs of releases, whether a
table's gene ids are an organism's, and the readers both modules share; never a verdict of a truth."""
import csv
import gzip
import os


def _rows(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def stable(gene):
    """A gene id without its version (`ENSG...12` to `ENSG...`); ids written without one are returned as they are."""
    head, _, tail = gene.rpartition(".")
    return head if head and tail.isdigit() else gene


MOLECULES_RULE = "exon50"  # the experiment's rule: a read is a gene's where its exons hold half of the read's bases


def molecule_pairs(folder, target):
    """{(library, a): path of classes.tsv} of every stored pair a to the target under the experiment's rule."""
    out = {}
    if not os.path.isdir(folder):
        return out
    for lib in sorted(os.listdir(folder)):
        base = os.path.join(folder, lib, MOLECULES_RULE)
        if not os.path.isdir(base):
            continue
        for pair in sorted(os.listdir(base)):
            a, _, b = pair.partition("_")
            path = os.path.join(base, pair, "classes.tsv")
            if a.isdigit() and b.isdigit() and int(b) == target and os.path.exists(path):
                out[(lib, int(a))] = path
    return out


def molecule_reads(folder, target, belongs):
    """The releases read by the stored pairs to the target of the libraries that are the organism's (their gene ids
    alone are read)."""
    return sorted({a for (_lib, a), path in molecule_pairs(folder, target).items()
                   if belongs([r["a_gene"] for r in _rows(path)])})


def expression_ids(path, belongs):
    """Whether the expression table is the organism's (its gene ids alone are read)."""
    return os.path.exists(path) and belongs([r["id"] for r in _rows(path)])


def belongs_to(genes, share=0.9):
    """A predicate: whether a list of gene ids is the organism's (at least `share` of them in `genes`)."""
    def test(ids):
        ids = [stable(i) for i in ids]
        return bool(ids) and sum(1 for i in ids if i in genes) >= share * len(ids)
    return test
