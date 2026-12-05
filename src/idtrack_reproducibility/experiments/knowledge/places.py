"""The variant archive's submitted gene symbols and the association catalogue's reported genes, judged by the place of
the variant (nothing of IDTrack is read by the truth).

Usage:
    python -m idtrack_reproducibility.experiments.knowledge.places build
    python -m idtrack_reproducibility.experiments.knowledge.places score [--version 0.1.3]

`build` writes `tables/places_entries.tsv.gz`, one row per unit:

- ClinVar: a submission (SCV) of `submission_summary` with a submitted gene symbol; its variant's GRCh38 interval from
  `variant_summary` (rows of assembly GRCh38; a variant without one is left out and counted); its date: the
  submission's `DateLastEvaluated` (the file carries no date of submission; `-` is `undated`, read at the target);
- the GWAS Catalog: an association with one lead variant placed on GRCh38 (`CHR_ID`, `CHR_POS`; associations of
  several variants are left out and counted) and each gene of its `REPORTED GENE(S)` (`intergenic`, `NR` and `NA`
  excluded); its date: the publication's `DATE`.

`score` reads every route's answer from the knowledge store (`updaters/`, `answers/<version>/`) and places each
answered gene by the target release's GTF (primary assembly): a symbol route's gene through the committee's Ensembl
column. Outcome: `on` (the gene's span overlaps the variant), `near` (within 5 kb; ClinVar), `off` (elsewhere; for
GWAS: on another chromosome or more than 5 Mb away, `far`, with `within_5mb` apart), `none`, `no_place` (an answered
gene without a span at the target), ties as `tie_on` / `tie_off`. The variant's own genes at the target (spans
overlapping it) give the stratum `place_genes` (0, 1, 2 or more: `ambiguous by place`). Writes
`scores/<version>/places_lines.tsv.gz` and `scores/<version>/places_rates.tsv` (units that ask the same question, one
symbol at one release for one place, are scored once and counted with their number `n`; the shares are of units, the
intervals Wilson's of units, which treats the repeated submissions of one variant as independent: a first count);
every route's rates for the open half, the sealed half and both of the fold (`fold.halves` of the unit: the committee
gene as `committee` reads the symbol; a symbol the committee does not read, the symbol), each row with its judged
units and the units left out as seen. The rates of IDTrack's routes on the sealed half and both, with those of every
route compared with them, lie in its sealed twin `places_rates_sealed.tsv`; `places_rates.tsv` holds the rest.
"""
import argparse
import collections
import datetime
import gzip
import io
import os
import zipfile

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import sealed_twin as ST
from idtrack_reproducibility.experiments.knowledge import names as N
from idtrack_reproducibility.experiments.knowledge import paths as P
from idtrack_reproducibility.experiments.knowledge import score as S
from idtrack_reproducibility.experiments.knowledge import tables as T
from idtrack_reproducibility.harness import harness_lib as H
from idtrack_reproducibility.harness.harness_lib import wilson
from idtrack_reproducibility.target import TARGET

COLUMNS = ("collection", "unit", "symbol", "date", "release_at_date", "chrom", "start", "end")
NEAR, FAR = 5_000, 5_000_000


def _date(s):
    try:
        return datetime.datetime.strptime(s.strip(), "%b %d, %Y").date().isoformat()
    except ValueError:
        return ""


def build():
    dates = T.release_dates()
    var = {}
    with gzip.open(P.raw("clinvar_variant_summary.txt.gz"), "rt") as fh:
        head = fh.readline().lstrip("#").rstrip("\n").split("\t")
        ix = {k: head.index(k) for k in ("Assembly", "Chromosome", "Start", "Stop", "VariationID")}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[ix["Assembly"]] == "GRCh38" and f[ix["Start"]].isdigit():
                var[f[ix["VariationID"]]] = (f[ix["Chromosome"]], int(f[ix["Start"]]), int(f[ix["Stop"]]))
    counts = collections.Counter()
    os.makedirs(P.tables(), exist_ok=True)
    with gzip.open(P.tables("places_entries.tsv.gz"), "wt") as out:
        out.write("\t".join(COLUMNS) + "\n")
        with gzip.open(P.raw("clinvar_submission_summary.txt.gz"), "rt") as fh:
            head = None
            for line in fh:
                if line.startswith("##"):
                    continue
                if line.startswith("#VariationID\t"):
                    head = line.lstrip("#").rstrip("\n").split("\t")
                    ix = {k: head.index(k) for k in ("VariationID", "DateLastEvaluated", "SCV", "SubmittedGeneSymbol")}
                    continue
                if head is None or line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                counts["clinvar_scv"] += 1
                s = f[ix["SubmittedGeneSymbol"]].strip()
                if not s or s == "-":
                    counts["clinvar_no_symbol"] += 1
                    continue
                v = var.get(f[ix["VariationID"]])
                if v is None:
                    counts["clinvar_no_grch38"] += 1
                    continue
                d = _date(f[ix["DateLastEvaluated"]])
                counts["clinvar_units"] += 1
                out.write("\t".join(("clinvar", f[ix["SCV"]], s, d, str(T.release_at(d, dates) if d else TARGET), *map(str, v))) + "\n")
        with zipfile.ZipFile(P.raw("gwas-catalog-associations-full.zip")) as z:
            name = z.namelist()[0]
            with z.open(name) as raw:
                fh = io.TextIOWrapper(raw, encoding="utf-8", errors="replace")
                head = fh.readline().rstrip("\n").split("\t")
                ix = {k: head.index(k) for k in ("DATE", "CHR_ID", "CHR_POS", "REPORTED GENE(S)", "PUBMEDID", "SNPS")}
                for i, line in enumerate(fh):
                    f = line.rstrip("\n").split("\t")
                    if len(f) < len(head):
                        continue
                    counts["gwas_associations"] += 1
                    c, p = f[ix["CHR_ID"]].strip(), f[ix["CHR_POS"]].strip()
                    if not c or not p.isdigit():
                        counts["gwas_not_one_placed_variant"] += 1
                        continue
                    d = f[ix["DATE"]].strip()[:10]
                    genes = [g.strip() for g in f[ix["REPORTED GENE(S)"]].split(",")]
                    genes = [g for g in genes if g and g.lower() not in ("intergenic", "nr", "na")]
                    if not genes:
                        counts["gwas_no_reported_gene"] += 1
                    for g in genes:
                        counts["gwas_units"] += 1
                        out.write("\t".join(("gwas", f"{i}:{f[ix['PUBMEDID']]}", g, d, str(T.release_at(d, dates) if d else TARGET),
                                             c, p, p)) + "\n")
    with open(P.tables("places_counts.tsv"), "w") as fh:
        for k, v in counts.items():
            fh.write(f"{k}\t{v}\n")
    print(dict(counts))


class Spans:
    def __init__(self):
        self.span = {}
        self.by_chrom = collections.defaultdict(list)
        for gid, r in H.gtf_genes("homo_sapiens", TARGET, "primary").items():
            s = (r["seqname"], int(r["start"]), int(r["end"]))
            self.span[gid] = s
            self.by_chrom[s[0]].append((s[1], s[2], gid))
        self.bins = collections.defaultdict(list)
        for c, lst in self.by_chrom.items():
            for a, b, g in lst:
                for k in range(a // 100_000, b // 100_000 + 1):
                    self.bins[(c, k)].append((a, b, g))

    def overlapping(self, c, a, b):
        out = set()
        for k in range(a // 100_000, b // 100_000 + 1):
            for x, y, g in self.bins.get((c, k), ()):
                if x <= b and y >= a:
                    out.add(g)
        return out


def distance(span, c, a, b):
    if span[0] != c:
        return None
    if span[1] <= b and span[2] >= a:
        return 0
    return min(abs(span[1] - b), abs(a - span[2]))


def score(version):
    hg, h_target = N.Hgnc(), S.hgnc_target()
    sp = Spans()
    e = pd.read_csv(P.tables("places_entries.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    e["year"] = e["date"].str[:4].replace("", "undated")
    # units that ask the same question (one symbol at one release for one place) are scored once, with their number
    e = e.groupby(["collection", "symbol", "year", "release_at_date", "chrom", "start", "end"]).size().reset_index(name="n")
    sym = S.symbol_answers(hg)
    ens = S.ensembl_answers()
    ans = pd.read_csv(P.answers(version, "answers.tsv.gz"), sep="\t", dtype=str, keep_default_na=False)
    idt = {(r, s, int(x) if x else None): tuple(y for y in b.split("|") if y)
           for r, s, x, b in zip(ans["route"], ans["symbol"], ans["from_release"], ans["best"])}
    routes = ROUTES
    cache = {}

    def genes_of(route, s, rel):
        key = (route, s, rel if route not in ("idtrack_none",) and route not in S.SYMBOL_ROUTES else None)
        if key in cache:
            return cache[key]
        if route in S.SYMBOL_ROUTES:
            hs = S.to_hgnc_symbols(sym[route].get(s, ()), hg, upper=(route == "upper"))
            g = {h_target.ensembl.get(h, "HGNC:" + h) for h in hs}
        elif route == "release_aware":
            g = set(ens["release_aware"].get((s, rel), ()))
        elif route == "idtrack_none":
            g = set(idt.get(("idtrack_none", s, None), ()))
        else:
            g = set(idt.get((route, s, rel), ()))
        cache[key] = g
        return g

    rows = []
    for u in e.itertuples(index=False):
        c, a, b, rel = u.chrom, int(u.start), int(u.end), int(u.release_at_date)
        own = sp.overlapping(c, a, b)
        ch, _ = hg.authority(u.symbol)
        unit = sorted(ch)[0] if len(ch) == 1 else u.symbol
        row = dict(collection=u.collection, symbol=u.symbol, year=u.year, chrom=c, start=a, end=b, n=u.n,
                   release_at_date=rel, place_genes=min(len(own), 2), unit=unit, fold=FO.fold(unit))
        for route in routes:
            g = genes_of(route, u.symbol, rel)
            if not g:
                o = "none"
            else:
                d = [distance(sp.span[x], c, a, b) if x in sp.span else "np" for x in g]
                if all(x == "np" for x in d):
                    o = "no_place"
                else:
                    dd = [x for x in d if x != "np"]
                    lim = NEAR if u.collection == "clinvar" else FAR
                    good = any(x is not None and x <= lim for x in dd)
                    o = ("on" if any(x == 0 for x in dd) else "near") if good else "off"
                    if len(g) > 1:
                        o = "tie_" + ("on" if good else "off")
            row[route] = o
        rows.append(row)
    df = pd.DataFrame(rows)
    os.makedirs(P.scores(version), exist_ok=True)
    df.to_csv(P.scores(version, "places_lines.tsv.gz"), sep="\t", index=False)
    S.write_halves(places_rates(df, ROUTES), P.scores(version, "places_rates.tsv"))
    print(len(df), "units")


ROUTES = ("exact", "upper", "hgnchelper", "limma_table", "seurat_today", "committee", "two_line", "release_aware",
          "idtrack_none", "idtrack_date", "idtrack_date_recorded")


def places_rates(df, routes):
    """Per collection, genes at the place, route and half (`fold.halves`): the units' outcomes, counted with their
    number `n`, Wilson's intervals; the questions, the judged units and the units left out as seen."""
    out = []
    for (coll, pg), whole in df.groupby(["collection", "place_genes"]):
        for half, d, left in ST.frame_halves(whole, S.EXPERIMENT, "unit", "fold"):
            n = int(d["n"].sum())
            for route in routes:
                rec = dict(collection=coll, place_genes=pg, route=route, fold=half, n=n, questions=len(d),
                           judged_units=ST.judged(d, "unit"), seen_left_out=left)
                for o in ("on", "near", "off", "tie_on", "tie_off", "none", "no_place"):
                    k = int(d.loc[d[route] == o, "n"].sum())
                    lo, hi = wilson(k, n)
                    rec[o], rec[f"{o}_share"], rec[f"{o}_lo"], rec[f"{o}_hi"] = k, k / n if n else 0, lo, hi
                out.append(rec)
    return pd.DataFrame(out)


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("build")
    s2 = sub.add_parser("score")
    s2.add_argument("--version", default="0.1.3")
    a = ap.parse_args(argv)
    build() if a.cmd == "build" else score(a.version)


if __name__ == "__main__":
    main()
