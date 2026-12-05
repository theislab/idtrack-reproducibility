"""The frame and the choice, from the survey's census records alone (no dataset opened): the human series that deposit
their authors' cell labels and whose lists carry gene ids beside symbols and date as whole lists; each series'
tissue read from its own words; the tissue chosen by rule; the datasets' order of trial (design.toml, `[frame]`,
`[choice]`; docs/experiments/integration.md, "The frame and the choice").

Usage: python -m idtrack_reproducibility.experiments.integration.frame

Writes `<experiments>/integration/frame/`: `series.tsv` (every series of the frame: its release, band, assembly,
tissue and why, fold, its holdings' sizes), `tissues.tsv` (per tissue: series, open, sealed, releases, span),
`order.tsv` (the chosen tissue's open series in their order of trial) and `choice.json` (the rule's result and the
sizes the fetch would take).
"""
import argparse
import collections
import csv
import hashlib
import json
import os
import re

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments.fold import fold
from idtrack_reproducibility.experiments.integration import layout as L
from idtrack_reproducibility.experiments.survey import analysis as AN
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import frame as SF
from idtrack_reproducibility.experiments.survey import pilot as P
from idtrack_reproducibility.experiments.survey import store as S

GRCH37_LAST = 75  # Ensembl froze the GRCh37 gene set at release 75 (survey.analysis.grch37_frozen)


def tissue_patterns(path=L.TISSUES):
    with open(path) as fh:
        return [(r["tissue"], re.compile(r["pattern"], re.I)) for r in csv.DictReader(fh, delimiter="\t")]


SAMPLE_FIELDS = ("!Sample_source_name_ch1", "!Sample_characteristics_ch1")


def sample_fields(soft):
    """{sample: {"source": [text], "chars": [(key, value)]}} from a SOFT file's head (gzip undone as far as it goes)."""
    import zlib
    data = soft
    if data[:2] == b"\x1f\x8b":
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        try:
            data = d.decompress(data)
        except zlib.error:
            data = b""
        if not d.eof and b"\n" in data:
            data = data[:data.rindex(b"\n")]
    out, where = {}, None
    for line in data.decode("utf-8", "replace").splitlines():
        if line.startswith("^"):
            where = line.split("=", 1)[1].strip() if line.startswith("^SAMPLE") and "=" in line else None
            continue
        if where is None or "=" not in line:
            continue
        field, text = (x.strip() for x in line.split("=", 1))
        if field not in SAMPLE_FIELDS:
            continue
        s = out.setdefault(where, {"source": [], "chars": []})
        if field == "!Sample_source_name_ch1":
            s["source"].append(text)
        else:
            k, _, v = text.partition(":")
            s["chars"].append((k.strip().lower(), v.strip()) if _ else ("", text))
    return out


def sample_tissue(fields, patterns, design):
    """(set of tissues, in vitro) of one sample (design.toml, `[frame]`)."""
    keys = set(design["tissue_keys"])
    vitro = re.compile(design["in_vitro"], re.I)
    texts = [v for k, v in fields["chars"] if k in keys] or fields["source"]
    in_vitro = any(k in set(design["in_vitro_keys"]) for k, _ in fields["chars"]) or any(vitro.search(t) for t in texts)
    found = {name for t in texts for name, rx in patterns if rx.search(t)}
    return found, in_vitro


def series_tissue(samples, patterns, design):
    """(tissue, why): the tissue every tissue-matching sample names alone (design.toml, `[frame]`)."""
    if not samples:
        return "unread", "no sample record in the SOFT head"
    seen, vitro, matched, several = collections.Counter(), 0, 0, 0
    for fields in samples.values():
        found, iv = sample_tissue(fields, patterns, design)
        vitro += iv
        if found:
            matched += 1
            seen.update(found)
            several += len(found) > 1
    if vitro:
        return "in_vitro", f"{vitro} of {len(samples)} samples in vitro"
    if not seen:
        return "unread", f"no tissue matched in {len(samples)} samples"
    if len(seen) == 1 and not several:
        return next(iter(seen)), f"{matched} of {len(samples)} samples"
    return "several", ";".join(f"{t}:{n}" for t, n in sorted(seen.items()))


def frame_series(design):
    """The frame's series: [dict(series, release, band, assembly, lists, pdat, year)] (design.toml, `[frame]`)."""
    org = design["organism"]
    series = {r["accession"]: r for r in CE.read_rows(CE.rec("series.jsonl"))}
    labels = {r["accession"]: r for r in CE.read_rows(CE.rec("labels.jsonl"))}
    lists = {r["list"]: r for r in CE.read_rows(CE.rec("lists.jsonl"))}
    human = {a for a, s in series.items() if s.get("organisms") == ["Homo sapiens"] and (labels.get(a) or {}).get("labelled")}
    dated = []
    for d in AN.overlap_datings():
        if d["series"] not in human or d["organism"] != org or not d.get("ids_band"):
            continue
        li = lists.get(d["list"]) or {}
        if not li.get("n_pairs_main"):
            continue  # gene ids beside symbols
        if (d.get("ids_coding_share") or 0) < design["whole"]:
            continue
        dated.append(d)
    by = collections.defaultdict(list)
    for d in dated:  # the assembly by the band: a band whose newest release is at or before 75 is of GRCh37
        asm = "GRCh37" if B.newest(d["ids_band"]) <= GRCH37_LAST else "GRCh38"
        by[(d["series"], asm)].append(d)
    out = []
    for (acc, asm), ds in sorted(by.items()):
        rel = AN.series_releases(ds)[(acc, org)]
        if rel["mixed"]:
            continue
        s = series[acc]
        # the series' release: the newest of the intersection of its lists' bands (survey.analysis.series_releases)
        out.append(dict(series=acc, assembly=asm, release=rel["release"],
                        band_lo=rel["band"][0], band_hi=rel["band"][-1], lists=rel["lists"], contents=rel["contents"],
                        pdat=s.get("pdat"), year=s.get("year"), n_samples=s.get("n_samples"), fold=fold(acc),
                        h5ad=len(labels[acc]["h5ad"]), metadata_tables=len(labels[acc]["metadata_tables"])))
    # a series of both assemblies is two references in one series: left out with the mixed ones
    twice = collections.Counter(r["series"] for r in out)
    return [r for r in out if twice[r["series"]] == 1]


def holdings(acc, store):
    """The bytes of the series' files by kind, from the census's stored listings (no request)."""
    off = CE.Offline(store)
    try:
        files, _ = SF.series_files(off, acc)
    except OSError:
        return {}, []
    by = collections.Counter()
    for f in files:
        by[f["kind"]] += f.get("bytes") or 0
    return dict(by), files


def order_of_trial(rows, choice):
    """The open series of the tissue in their order of trial (design.toml, `[choice]`): one series per spread release,
    ascending; then, round by round, the next unused series of every release, ascending."""
    n = choice["n_series"]
    key = lambda acc: hashlib.sha256(f"{choice['seed']}:{acc}".encode()).hexdigest()  # noqa: E731
    by = collections.defaultdict(list)
    for r in rows:
        by[r["release"]].append(r)
    for v in by.values():
        v.sort(key=lambda r: key(r["series"]))
    rel = sorted(by)
    if len(rel) > n:
        first = [rel[i] for i in sorted({round(i * (len(rel) - 1) / (n - 1)) for i in range(n)})]
    else:
        first = rel
    used = collections.Counter()
    out = []
    for r in first:
        out.append(dict(by[r][0], round=1, spread_release=True))
        used[r] += 1
    rnd = 2
    while len(out) < len(rows):
        for r in rel:
            if used[r] < len(by[r]):
                out.append(dict(by[r][used[r]], round=rnd, spread_release=r in first))
                used[r] += 1
        rnd += 1
    for i, o in enumerate(out, 1):
        o["rank"] = i
    return out


def choose_tissue(rows, choice):
    by = collections.defaultdict(list)
    for r in rows:
        if r["tissue"] not in ("several", "in_vitro", "unread"):
            by[r["tissue"]].append(r)
    table = []
    for t, rs in by.items():
        rels = [r["release"] for r in rs]
        table.append(dict(tissue=t, series=len(rs), open=sum(r["fold"] == "open" for r in rs),
                          sealed=sum(r["fold"] == "sealed" for r in rs), releases=len(set(rels)),
                          first=min(rels), last=max(rels), span=max(rels) - min(rels),
                          assemblies=";".join(sorted({r["assembly"] for r in rs}))))
    table.sort(key=lambda r: (-r["series"], -r["span"], r["tissue"]))
    wide = [r for r in table if r["span"] >= choice["min_span"]]
    pick = (wide or table)[0] if table else None
    return pick, table


def write_tsv(path, rows, cols=None):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cols = cols or (list(rows[0]) if rows else [])
    with open(path + ".tmp", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if r.get(c) is None else str(r.get(c)) for c in cols) + "\n")
    os.replace(path + ".tmp", path)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.parse_args(argv)
    design = L.design()
    patterns = tissue_patterns()
    store = S.Store()
    rows = frame_series(design["frame"])
    for r in rows:
        acc = r["series"]
        name = f"{acc}/{acc}_family.soft.gz"
        name = name if store.has(name) else P.soft_name(acc)
        if store.has(name):
            r["tissue"], r["tissue_why"] = series_tissue(sample_fields(store.read(name)), patterns, design["frame"])
        else:
            r["tissue"], r["tissue_why"] = "unread", "no SOFT head in the store"
        kinds, _ = holdings(acc, store)
        r["bytes_h5ad"] = kinds.get("h5ad", 0)
        r["bytes_matrix"] = sum(kinds.get(k, 0) for k in ("mtx", "h5", "bundle", "list", "barcodes", "table"))
    write_tsv(L.frame("series.tsv"), rows)
    pick, table = choose_tissue(rows, design["choice"])
    write_tsv(L.frame("tissues.tsv"), table)
    chosen = [r for r in rows if pick and r["tissue"] == pick["tissue"] and r["fold"] == "open"]
    order = order_of_trial(chosen, design["choice"])
    write_tsv(L.frame("order.tsv"), order)
    first = order[:design["choice"]["n_series"]]
    out = dict(frame=len(rows), tissues=len(table), tissue=pick,
               classes=dict(collections.Counter(r["tissue"] for r in rows if r["tissue"] in ("several", "in_vitro", "unread"))),
               assemblies=dict(collections.Counter(r["assembly"] for r in rows)),
               open_series_of_tissue=len(chosen), first_trial=[o["series"] for o in first],
               first_trial_releases=[o["release"] for o in first],
               first_trial_bytes=dict(h5ad=sum(o["bytes_h5ad"] for o in first), matrix=sum(o["bytes_matrix"] for o in first)),
               design_sha256=L.design_sha256(), tissues_sha256=L.sha256_file(L.TISSUES))
    with open(L.frame("choice.json") + ".tmp", "w") as fh:
        json.dump(out, fh, indent=1, sort_keys=True)
    os.replace(L.frame("choice.json") + ".tmp", L.frame("choice.json"))
    print(json.dumps(out, indent=1, sort_keys=True))


if __name__ == "__main__":
    main()
