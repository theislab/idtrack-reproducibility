"""Date every list by the overlap of its identifiers with each release's gene table: the primary dating (no graph).

    python -m idtrack_reproducibility.experiments.vocabularies.date --data <data root> --release-dates <csv>

Reads the lists (`lists.py`) and the presence tables (`profiles.py`); writes
`<data>/experiments/vocabularies/derived/dating/`:

- `profiles.tsv.gz`: per list, kind of identifier, basis and release, the count of distinct tokens present;
- `overlap.tsv`: per list, kind and basis, the dating (`design.toml`, [dating]): n, found at one release at least,
  of no release, the best count and its releases, the range, its width, the class (whole, near, no_single, spread),
  the best union of two releases, the GRCh37 label, the stated release and whether the range holds it, and the
  distance of the range's last release from the target release in releases and in years.

Two bases: `all` counts a gene id at a release wherever the release lists it; `primary` counts it only where it lies
on a chromosome or a scaffold of the primary assembly (patches and alternative haplotypes apart). Symbols, versioned
ids and protein ids have the basis `all` only.
"""
import argparse
import csv
import datetime
import gzip
import itertools
import json
import os
import re

from idtrack_reproducibility.experiments.vocabularies import roster
from idtrack_reproducibility.target import TARGET
from idtrack_reproducibility.experiments.vocabularies.profiles import Presence

MONTHS = {m: i for i, m in enumerate(["January", "February", "March", "April", "May", "June", "July", "August",
                                      "September", "October", "November", "December"], 1)}


def release_dates(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh):
            month, year = r["published"].split()
            out[int(r["release"])] = datetime.date(int(year), MONTHS[month], 15)
    return out


def read_tokens(data, lid):
    path = os.path.join(data, "experiments", "vocabularies", "derived", "lists", f"{lid}.tsv.gz")
    with gzip.open(path, "rt") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def dating(masks, releases, first, design):
    """The dating of one set of tokens given their release masks (module docstring)."""
    n = len(masks)
    per = {}
    for r in releases:
        b = 1 << (r - first)
        bits = 0
        for i, m in enumerate(masks):
            if m & b:
                bits |= 1 << i
        per[r] = bits
    counts = {r: per[r].bit_count() for r in releases}
    found = sum(1 for m in masks if m)
    best = max(counts.values()) if counts else 0
    best_rel = [r for r in releases if counts[r] == best and best > 0]
    tol = design["dating"]["range_tolerance"]
    rng = [r for r in releases if best > 0 and counts[r] >= best * (1 - tol)]
    near = design["dating"]["near_share"]
    union2, pair = 0, None
    cand = sorted(releases, key=lambda r: -counts[r])[:20]
    for a, b in itertools.combinations(cand, 2):
        u = (per[a] | per[b]).bit_count()
        if u > union2:
            union2, pair = u, (a, b)
    if found == 0:
        cls = "none_found"
    elif best == found:
        cls = "whole"
    elif best >= near * found:
        cls = "near"
    elif union2 >= near * found:
        cls = "no_single"
    else:
        cls = "spread"
    return dict(n=n, found=found, no_release=n - found, best=best, best_releases=best_rel, range=rng,
                width=(max(rng) - min(rng) + 1) if rng else 0, cls=cls, union2=union2, union2_pair=pair,
                counts=counts)


def stated_holds(stated, rng, grch37):
    if not stated or not rng:
        return ""
    if stated == "GRCh37":
        return "yes" if grch37 else "no"
    rels = [int(x) for x in stated.replace("and", " ").split() if x.isdigit()]
    return "yes" if any(r in rng for r in rels) else "no"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    ap.add_argument("--release-dates", required=True, help="CSV release,published ('Month Year')")
    a = ap.parse_args(argv)
    design = roster.design()
    dates = release_dates(a.release_dates)
    g37 = design["releases"]["grch37"]
    clone = [re.compile(c) for c in design["symbols"]["clone_name"]]
    pres = {o: Presence(a.data, o) for o in ("homo_sapiens", "mus_musculus")}
    out = os.path.join(a.data, "experiments", "vocabularies", "derived", "dating")
    os.makedirs(out, exist_ok=True)
    rows, prof = [], []
    for row in roster.read():
        lid = row["list_id"]
        try:
            toks = read_tokens(a.data, lid)
        except FileNotFoundError:
            continue
        groups = {}
        for t in toks:
            org = t["organism"] if t["kind"] != "symbol" else row["organism"].split("+")[0]
            tok = t["token"]
            if t["kind"] == "gene_id_par":  # Ensembl's ENSGR ids: the Y copy of a pseudoautosomal gene
                tok = "ENSG0" + tok.split(".")[0][len("ENSGR"):]
                groups.setdefault(("gene_id_par", org), []).append(tok)
                continue
            if t["kind"] == "gene_id_marked_deprecated":
                groups.setdefault(("gene_id_marked_deprecated", org), []).append(tok[len("DEPRECATED_"):])
                continue
            if t["kind"] == "gene_id_made_unique":
                groups.setdefault(("gene_id_made_unique", org), []).append(tok.rsplit("-", 1)[0])
                continue
            if t["kind"] == "versioned_gene_id":  # GENCODE's copies on Y's pseudoautosomal region carry _PAR_Y
                tok = tok.replace("_PAR_Y", "")
                groups.setdefault(("gene_id_unversioned", org), []).append(tok.split(".")[0])
            groups.setdefault((t["kind"], org), []).append(tok)
        for (kind, org), items in sorted(groups.items()):
            items = list(dict.fromkeys(items))
            P = pres[org]
            look = "gene_id" if kind.startswith("gene_id") else kind
            bases = ["all", "primary"] if look == "gene_id" else (["all", "named"] if kind == "symbol" else ["all"])
            for basis in bases:
                if basis == "named":
                    items_b = [x for x in items if not any(c.match(x) for c in clone)]
                    masks = [P.mask(look, x) for x in items_b]
                elif basis == "all":
                    items_b = items
                    masks = [P.mask(look, x) for x in items]
                else:
                    items_b = items
                    masks = [P.seqmask(x, "chrom") | P.seqmask(x, "scaffold") for x in items]
                d = dating(masks, P.releases, P.first, design)
                grch37 = bool(d["range"]) and g37[0] <= min(d["best_releases"]) <= g37[1] and \
                    d["counts"].get(75, 0) == d["best"]
                last = max(d["range"]) if d["range"] else None
                years = round((dates[TARGET] - dates[last]).days / 365.25, 1) if last else ""
                alt_only = sum(1 for x in items if look == "gene_id" and P.gene_mask.get(x, 0)
                               and not (P.seqmask(x, "chrom") | P.seqmask(x, "scaffold")))
                rows.append(dict(list_id=lid, kind=kind, organism=org, basis=basis, n=d["n"], found=d["found"],
                                 no_release=d["no_release"], best=d["best"],
                                 best_share=round(d["best"] / d["n"], 6) if d["n"] else "",
                                 best_releases=" ".join(map(str, d["best_releases"])),
                                 range=f"{min(d['range'])}-{max(d['range'])}" if d["range"] else "",
                                 width=d["width"], cls=d["cls"], dated="yes" if 0 < d["width"] <= design["dating"]["dated_width"] else "no",
                                 union2=d["union2"], union2_pair=" ".join(map(str, d["union2_pair"] or ())),
                                 never_coexist=d["n"] - d["best"], grch37="yes" if grch37 else "",
                                 alt_only_ids=alt_only if look == "gene_id" else "",
                                 stated=row["stated_release"], stated_kind=row["stated_kind"],
                                 stated_in_range=stated_holds(row["stated_release"], d["range"], grch37),
                                 # the two distances count to the target release; their columns keep the names of
                                 # the published table, which the paper reads, until a run of the target replaces it
                                 releases_from_115=(TARGET - last) if last else "", years_from_115=years))
                for r, c in d["counts"].items():
                    prof.append((lid, kind, org, basis, r, c, d["n"]))
        print(lid, flush=True)
    cols = list(rows[0].keys())
    with open(os.path.join(out, "overlap.tsv"), "w") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with gzip.open(os.path.join(out, "profiles.tsv.gz"), "wt") as fh:
        fh.write("list_id\tkind\torganism\tbasis\trelease\tcount\tn\n")
        for p in prof:
            fh.write("\t".join(map(str, p)) + "\n")
    with open(os.path.join(out, "design_used.json"), "w") as fh:
        json.dump({"design_sha256": roster.checksum(roster.DESIGN), "roster_sha256": roster.checksum(roster.ROSTER)}, fh)


if __name__ == "__main__":
    main()
