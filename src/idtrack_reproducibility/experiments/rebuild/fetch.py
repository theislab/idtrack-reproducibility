"""Fetch the GTF files of an organism's releases into the experiment's store (`store.py`).

For each release the folder `release-<r>/gtf/<organism>/` is listed; the file taken is the one with the most genes
Ensembl publishes for the release: `<Organism>.<assembly>.<r>.chr_patch_hapl_scaff.gtf.gz` where it exists (the
chromosomes, unplaced scaffolds, patches and haplotypes), else `<Organism>.<assembly>.<r>.gtf.gz` (the primary
assembly). The file is checked against the folder's `CHECKSUMS`. No release after the target release (`target.py`) is
fetched.

    python -m idtrack_reproducibility.experiments.rebuild.fetch --organism homo_sapiens --releases 75-<target>
"""
import argparse
import re

from idtrack_reproducibility.experiments.rebuild import store as S
from idtrack_reproducibility.target import TARGET

LAST = TARGET  # the last release this experiment reads: the target release; no later release is read


def releases(text):
    out = []
    for part in text.split(","):
        a, _, b = part.partition("-")
        out += list(range(int(a), int(b or a) + 1))
    if any(r > LAST for r in out):
        raise SystemExit(f"releases after {LAST} are held out")
    return out


def choose(names, organism, release):
    """The GTF file of a release's folder listing: the patch-inclusive file where there is one, else the main one."""
    org = organism[0].upper() + organism[1:]
    main = [n for n in names if re.fullmatch(re.escape(org) + r"\.[^/]+\." + str(release) + r"\.gtf\.gz", n)
            and ".chr." not in n and "abinitio" not in n and "chr_patch" not in n]
    patch = [n for n in names if n.endswith(f".{release}.chr_patch_hapl_scaff.gtf.gz")]
    if patch:
        return patch[0], "chr_patch_hapl_scaff"
    if main:
        return main[0], "main"
    return None, None


def run(organism, rels):
    for r in rels:
        folder = f"{S.HOST}release-{r}/gtf/{organism}/"
        names = [n for n, _ in S.listing(folder, asked=f"GTF folder of {organism} at release {r}")]
        name, kind = choose(names, organism, r)
        if name is None:
            print(f"{organism} {r}: no GTF in {folder}", flush=True)
            continue
        sums = S.checksums(folder)
        path = S.fetch(folder + name, asked=f"GTF of {organism} at release {r} ({kind})", checksums=sums)
        print(f"{organism} {r}: {path}", flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--organism", required=True)
    ap.add_argument("--releases", required=True, help="e.g. 75-100 or 90,91")
    a = ap.parse_args(argv)
    run(a.organism, releases(a.releases))


if __name__ == "__main__":
    main()
