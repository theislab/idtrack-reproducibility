"""A first look at intake: which genes of a depositor's own list a hosted copy lacks (docs/experiments/portal.md,
"Intake"). Imports nothing of `idtrack`.

    python -m idtrack_reproducibility.experiments.portal.intake [--want 5] [--max-collections 60]

The rule, fixed before any collection was looked at (`INTAKE_RULE`): the human datasets of the Census build
2025-11-08, by `dataset_id` as text; each one's collection asked once of the portal's curation API; a dataset kept
when its collection's links name exactly one GEO series not taken before and that series (else its first sample in
accession order) holds a gene list file by the survey's frame; five datasets, or 60 collections asked. For each: the
depositor's list (the first such file by name) read by the survey's reader; the hosted copy's ids read from its
`.h5ad` by byte ranges (the survey's `RangeFile`); the list dated by overlap alone (the release whose GTF holds the
largest share of its ids; no IDTrack); every depositor id absent from the hosted copy classed: in the pin's reference
(absent by the depositor's or curators' choice, not by the validator) or not (an id the validator rejects), and the
latter by the three tiers of Ensembl's record walked from the dated release to 114. Writes `<derived>/intake_datasets.tsv`
and `<derived>/intake_absent.tsv`.

A collection, a series' listing, a gene list or a hosted copy's bytes are passed over only on the service's answer that
it holds no such record (HTTP 404 or 410), which the readers read as no file; any other failure
(a passing one: a transport error or a time-out of any kind, a 5xx, a 408 or a 429, a body cut short; or another
status) ends the step with a non-zero exit, so that no collection takes another's place because of it
(`failure.answered`). A hosted copy's 416 whose `Content-Range` says the file ends before the range asked (`bytes */n`)
is the portal's answer for an empty file, read as before (no size, the reader's problem recorded); any other 416 stops.
"""
import argparse
import collections
import json
import os
import re

from idtrack_reproducibility.experiments import failure as FA
from idtrack_reproducibility.experiments.portal import lists as L
from idtrack_reproducibility.experiments.portal import store as P
from idtrack_reproducibility.experiments.portal import truth as TR
from idtrack_reproducibility.experiments.survey import frame as SF
from idtrack_reproducibility.experiments.survey import ranges as SR
from idtrack_reproducibility.experiments.survey import reader as SRD
from idtrack_reproducibility.experiments.survey import store as SS
from idtrack_reproducibility.harness import harness_lib as H

INTAKE_RULE = "intake_rule.md of the pilot (the module docstring states it)"
BUILD = "2025-11-08"
PIN = 114
API = "https://api.cellxgene.cziscience.com/curation/v1/collections/"
HOSTED = "https://datasets.cellxgene.cziscience.com/"
GSE = re.compile(r"(GSE\d+)")


class Adapter:
    """The survey's fetcher interface (`get(url, name, accession, byte_range=..., ext=...)`) over this store; a request
    that gave no file for another reason than the service's answer that it holds none stops the step."""

    def __init__(self, fetcher, prefix):
        self.f, self.prefix, self.store = fetcher, prefix, fetcher.store

    def get(self, url, name, accession, *, params=None, byte_range=None, ext="bin"):
        row = self.f.get(url, f"{self.prefix}/{name}", params=params, ext=ext, what=accession, byte_range=byte_range)
        headers = self.store.headers_of(row["request_id"]) if row.get("http_status") == 416 else None
        FA.answered("portal", row, byte_range, headers)  # a 416 past an empty file's end is its answer
        return row


class Answered:
    """The survey's fetcher, its rows read as `Adapter` reads them: an absent answer is the caller's to read, as no
    file; any other failure stops the step."""

    def __init__(self, fetcher):
        self.f, self.store = fetcher, fetcher.store

    def get(self, *a, **k):
        row = self.f.get(*a, **k)
        FA.answered("portal", row)
        return row


def human_datasets():
    import gzip
    ds = L.read_tsv(os.path.join(P.derived_root(), f"census_datasets_{BUILD}.tsv"))
    present = set()
    with gzip.open(os.path.join(P.derived_root(), f"census_presence_{BUILD}_homo_sapiens.tsv.gz"), "rt") as fh:
        next(fh)
        for line in fh:
            present.add(line.rstrip("\n").split("\t")[1])
    return sorted((d for d in ds if d["dataset_id"] in present), key=lambda d: d["dataset_id"])


def date_by_overlap(ids, releases):
    """(release, share) whose GTF holds the largest share of the ids (the earliest on a tie)."""
    best = (None, -1.0)
    for r in releases:
        g = H.gtf_genes("homo_sapiens", r)
        share = sum(1 for x in ids if x in g) / len(ids) if ids else 0.0
        if share > best[1]:
            best = (r, share)
    return best


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--want", type=int, default=5)
    ap.add_argument("--max-collections", type=int, default=60)
    a = ap.parse_args(argv)
    f = P.Fetcher(log=print)
    geo = Answered(SS.Fetcher(store=SS.Store(os.path.join(P.raw_root(), "geo"))))
    hosted = Adapter(f, "hosted")
    asked, taken, kept, out_abs = [], set(), [], []
    for d in human_datasets():
        if len(kept) >= a.want or len(set(asked)) >= a.max_collections:
            break
        cid = d["collection_id"]
        if cid not in asked:
            asked.append(cid)
        row = f.get(API + cid, f"curation_api/collections/{cid}.json", ext="json", what=cid)
        if not FA.answered("portal", row):  # the portal's answer that it holds no such collection
            continue
        coll = json.loads(f.store.read(row["endpoint"]))
        series = sorted({m.group(1) for ln in coll.get("links", []) for m in [GSE.search(ln.get("link_url") or "")]
                         if m and "ncbi.nlm.nih.gov/geo" in (ln.get("link_url") or "")})
        if len(series) != 1 or series[0] in taken:
            continue
        acc = series[0]
        files, status = SF.series_files(geo, acc)
        lf = SF.list_files(files)
        pick = lf.get("series") or (lf[sorted(k for k in lf if k != "series")[0]] if lf else None)
        if not pick:
            continue
        lst = pick[0]
        lrow = geo.get(lst["url"], f"{acc}/{lst['name']}", acc)
        if lrow.get("http_status") != 200:
            continue
        reading = SRD.read_list(geo.store.read(lrow["endpoint"]), lst["name"])
        dep = reading.get("ids", {}).get("homo_sapiens", [])
        if not dep:
            continue
        taken.add(acc)
        url = HOSTED + d["dataset_version_id"] + ".h5ad"
        size = SR.size_of(hosted, url, d["dataset_version_id"] + ".h5ad", d["dataset_version_id"])
        ids, syms, cost = SR.h5_genes(hosted, url, d["dataset_version_id"] + ".h5ad", d["dataset_version_id"], size)
        host_ids = {x for x in (ids or []) + (syms or []) if x and x.startswith("ENSG")}
        kept.append(dict(dataset_id=d["dataset_id"], dataset_version_id=d["dataset_version_id"], collection_id=cid,
                         dataset_title=d["dataset_title"], series=acc, list_file=lst["name"], list_where=lst["where"],
                         depositor_ids=len(dep), hosted_ids=len(host_ids), hosted_bytes_read=cost["bytes"],
                         hosted_requests=cost["requests"], hosted_size=size, hosted_problem=cost["problem"] or ""))
        print(kept[-1], flush=True)
    rels = [r for r in H.gtf_releases("homo_sapiens") if 76 <= r <= TR.TARGET]
    if kept:
        from idtrack_reproducibility.harness.make_queries import Truth
        T = Truth("homo_sapiens", TR.TARGET)
        sub = TR.SubGeneRecord("homo_sapiens", T)
        pin = H.gtf_genes("homo_sapiens", PIN, "primary")
        ref = None
        try:
            c = {r["migration"]: r for r in L.read_tsv(os.path.join(P.derived_root(), "commits.tsv"))}["schema_7_0"]
            ref = L.read_reference(f.store.read(
                f"curation/{c['new_ref']}/{L.GENES_PATH.format(gene_dir=c['gene_dir'], organism='homo_sapiens')}"))
        except Exception:  # noqa: BLE001  (without the portal's reference, the pin's GTF stands for it)
            ref = pin
        new_t2g, new_p2g, _, _ = TR.tx_tables("homo_sapiens", PIN)
        for k in kept:
            reading = SRD.read_list(geo.store.read(f"{k['series']}/{k['list_file']}"), k["list_file"])
            dep = reading["ids"]["homo_sapiens"]
            r0, share = date_by_overlap(dep, rels)
            k.update(dated_release=r0, dated_share=round(share, 4))
            url = HOSTED + k["dataset_version_id"] + ".h5ad"
            ids, syms, _ = SR.h5_genes(hosted, url, k["dataset_version_id"] + ".h5ad", k["dataset_version_id"],
                                       k["hosted_size"])
            host_ids = {x for x in (ids or []) + (syms or []) if x and x.startswith("ENSG")}
            old_genes = H.gtf_genes("homo_sapiens", r0)
            _, _, old_gt, old_gp = TR.tx_tables("homo_sapiens", r0)
            between = [x for x in T.rels if r0 < x <= TR.TARGET]
            cnt = collections.Counter()
            for g in dep:
                if g in host_ids:
                    continue
                if g in ref:
                    cls = "absent_but_in_pin"
                else:
                    walk = T.walk_series(g, r0, between, strict=True, living=True).get(PIN, set()) - {g}
                    txg = set()
                    for kind, idset, to_gene in (("transcript", old_gt.get(g, ()), new_t2g),
                                                 ("translation", old_gp.get(g, ()), new_p2g)):
                        for x in sub.walk(kind, idset, r0, PIN):
                            y = to_gene.get(x)
                            if y and y != g and y in pin:
                                txg.add(y)
                    cls = TR.record_class(g, walk, set(), old_genes, pin, "place_not_read", txg)[0]
                    if cls.startswith("no_successor"):
                        cls = "no_recorded_successor"
                    if g not in old_genes:
                        cls = "not_at_dated_release:" + cls
                    cnt[cls] += 1
                    out_abs.append(dict(dataset_id=k["dataset_id"], series=k["series"], feature_id=g, dated_release=r0,
                                        record_class=cls, successors="|".join(sorted(walk or txg)),
                                        successor_in_hosted="|".join(sorted(x for x in (walk or txg) if x in host_ids))))
                    continue
                cnt[cls] += 1
            k.update({f"absent_{c}": n for c, n in sorted(cnt.items())})
            k["absent_total"] = sum(cnt.values())
    cols = sorted({c for k in kept for c in k}, key=lambda c: (c.startswith("absent_"), c))
    L.write_tsv(os.path.join(P.derived_root(), "intake_datasets.tsv"), kept, cols)
    L.write_tsv(os.path.join(P.derived_root(), "intake_absent.tsv"), out_abs,
                ["dataset_id", "series", "feature_id", "dated_release", "record_class", "successors",
                 "successor_in_hosted"])
    print("collections asked", len(asked), "datasets kept", len(kept))


if __name__ == "__main__":
    main()
