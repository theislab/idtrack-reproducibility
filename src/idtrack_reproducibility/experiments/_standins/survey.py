"""The stand-in of the experiment `survey` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

NULL = "#unresolved"
"""A string's answer in a conversion table where nothing is answered (`conversions.answer_key` of no target)."""


def kind_fields(given, n, found, band, counts):
    """A kind's fields of `survey/dating.py`'s row (`dating.SCHEMA`) from a dating by overlap: `given` values, `n` of
    them distinct, `found` of those counted at a release, the band and the counts per release ({release: count})."""
    if not given:
        return dict(n=0)
    if not found:
        return dict(n=given, error="none of the strings counts at any release", seconds=0.0)
    inside = [c for r, c in counts.items() if int(r) in set(band)]
    outside = [c for r, c in counts.items() if int(r) not in set(band)]
    return dict(n=given, found=found, not_found=n - found, band=list(band), band_lo=band[0], band_hi=band[-1],
                band_n=len(band), margin=max(inside) - max(outside) if outside else None, seconds=0.0, counts=counts)


def row(d, kinds, empty):
    """A row of IDTrack's dating file: the reading `d` (list, series, where, organism, content), its kinds' fields
    (`kinds`: {kind: fields}; with `empty`, only how many values each kind gives), with or without `dated_as`."""
    out = dict(list=d["list"], series=d["series"], where=d["where"], organism=d["organism"], content=d["content"],
               graph="", idtrack=EX.LABEL, idtrack_commit="")
    for kind, f in kinds.items():
        out.update({f"{kind}_{k}": v for k, v in f.items() if not empty or k == "n"})
    if d.get("dated_as"):
        out["dated_as"] = d["dated_as"]
    return out


def write_rows(path, rows):
    import json
    with open(path, "w") as fh:
        for r in rows:
            fh.write(json.dumps(r, sort_keys=True) + "\n")


def pilot(ctx, org):
    """`records/datings_<organism>.jsonl` (`survey:dating`): each pilot list of the organism dated by overlap with
    every release's gene table (`overlap.tables`, `overlap.date`), as `dating.py` dates it (lists of one content once,
    `dated_as`)."""
    from idtrack_reproducibility.experiments.survey import census as CE
    from idtrack_reproducibility.experiments.survey import dating as DA
    from idtrack_reproducibility.experiments.survey import halves as HV
    from idtrack_reproducibility.experiments.survey import overlap as OV

    rels, ids, names, _, _ = OV.tables(org)
    rows, by_content = [], {}
    for rd in CE.read_rows(ctx.path("records", "readings.jsonl")):
        if rd.get("organism") != org:
            continue
        content = rd["content_file"] if "content_file" in rd else DA.content_of(rd)
        if "content_file" in rd and content not in by_content:
            rd = dict(rd, **{k: v for k, v in CE.get_content(content).items() if k in DA.KINDS})
        d = dict(rd, content=content)
        if content in by_content:
            kinds, d["dated_as"] = by_content[content]
        else:
            kinds = {}
            for kind, masks in (("ids", ids), ("symbols", names)):
                values = rd.get(kind) or []
                o = OV.date(values, masks, len(rels)) if values else None
                kinds[kind] = (kind_fields(len(values), o["n"], o["found_any"], [rels[i] for i in o["band"]],
                                           {str(rels[i]): int(c) for i, c in enumerate(o["counts"])})
                               if o else dict(n=0))
            by_content[content] = (kinds, rd["list"])
        rows.append(row(d, kinds, ctx.empty(HV.series_of(d))))
    write_rows(ctx.dst("records", f"datings_{org}.jsonl"), rows)


def census(ctx, orgs, overlap):
    """`records/census/datings/idtrack-<label>/<organism>_0of1.jsonl` (`survey:census_dating`): each census list
    dated by overlap (`overlap`: `analysis.overlap_datings`, the census's own dating shaped like IDTrack's; its count
    of values is of distinct values), lists of one content once (`dated_as`). Returns the rows as dated, before any is
    left empty."""
    from idtrack_reproducibility.experiments.survey import halves as HV

    dated = {}
    for org in orgs:
        rows, out, first = [], [], {}
        for d in overlap:
            if d["organism"] != org:
                continue
            d = dict(d)
            if d["content"] in first:
                d["dated_as"] = first[d["content"]]
            first.setdefault(d["content"], d["list"])
            kinds = {kind: kind_fields(d[f"{kind}_n"], d[f"{kind}_n"], d[f"{kind}_found_any"], d[f"{kind}_band"],
                                       d[f"{kind}_counts"]) if d.get(f"{kind}_band") else dict(n=0)
                     for kind in ("ids", "symbols")}
            rows.append(row(d, kinds, False))
            out.append(row(d, kinds, ctx.empty(HV.series_of(d))))
        write_rows(ctx.dst("records", "census", "datings", f"idtrack-{EX.LABEL}", f"{org}_0of1.jsonl"), out)
        dated[org] = rows
    return dated


def conversions(ctx, dated, overlap):
    """`records/census/conversions/idtrack-<label>/<organism>/<release>.json.gz` (`survey:census_conversions`): every
    string of the plan (`conversions.plan`: the whole lists' strings and their bands' releases, and `none`) answered
    with nothing (the null rule), on the lists as dated before any is left empty, so that the tables are the same in
    both runs and hold every string a plan of either run names."""
    import gzip
    import io

    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import conversions as CV
    from idtrack_reproducibility.target import TARGET

    keep = {d["list"] for d in overlap if AN.whole(d) and not AN.grch37_frozen(d)}
    for org, rows in dated.items():
        strings, releases = set(), set()
        for d in rows:
            if d["list"] not in keep:
                continue
            doc = AN.content(d["content"])
            for kind in CV.KINDS:
                if d.get(f"{kind}_band"):
                    strings.update(doc.get(kind) or [])
                    releases.update(int(r) for r in d[f"{kind}_band"])
        if not strings:
            continue
        table = dict.fromkeys(sorted(strings), NULL)
        digest = CV.digest(sorted(strings), dict(idtrack=EX.LABEL, idtrack_commit=""))
        for r in sorted(r for r in releases if r <= TARGET) + ["none"]:
            path = ctx.dst("records", "census", "conversions", f"idtrack-{EX.LABEL}", org, f"{r}.json.gz")
            with io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0)) as fh:
                CV.write_table(fh, table, digest)


@SI.register("survey")
def survey(ctx):
    """IDTrack's datings of `survey/dating.py` (the pilot's lists, `dating`; the census's, `census_dating`) are the
    survey's own dating by overlap with every release's gene table (`overlap.py`: the same rule of a band, applied to
    the tables), in IDTrack's rows; the conversions of the whole lists (`census_conversions`) are null; the instance's
    opening (`instance_opening`) is read by no summary and is not written. The unit of a list is its series
    (`halves.series_of`): a list of a series sealed as drawn keeps how many values it gives and no dating."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import steps as ST

    for org in ctx.organisms:
        if org in ST.DATED:
            pilot(ctx, org)
    overlap = AN.overlap_datings()
    conversions(ctx, census(ctx, [o for o in ctx.organisms if o in ST.FIVE], overlap), overlap)


def emptied_dating(r):
    """A row of IDTrack's dating file (`dating.SCHEMA`) with its dating left empty, as the stand-in writes it: the
    reading's fields, the code that dated it and `dated_as` as they were, each kind with how many values it gives
    (`<kind>_n`) and nothing of its dating."""
    from idtrack_reproducibility.experiments.survey import dating as DA

    return {k: v for k, v in r.items() if not k.startswith(tuple(f"{kind}_" for kind in DA.KINDS))
            or k in {f"{kind}_n" for kind in DA.KINDS}}


def held_strings(rows, kept):
    """(the strings of every list of `rows`, those of the lists whose series `kept(series)` keeps): the ids and symbols
    of each list's content (`analysis.content`), each content read once."""
    from idtrack_reproducibility.experiments.survey import analysis as AN
    from idtrack_reproducibility.experiments.survey import conversions as CV
    from idtrack_reproducibility.experiments.survey import halves as HV

    by_content = {}
    for d in rows:
        by_content[d["content"]] = by_content.get(d["content"], False) or kept(HV.series_of(d))
    every, keep = set(), set()
    for sha, k in by_content.items():
        doc = AN.content(sha)
        strings = [x for kind in CV.KINDS for x in doc.get(kind) or []]
        every.update(strings)
        if k:
            keep.update(strings)
    return every, keep


@SI.register_emptier("survey")
def empty(ctx):
    """IDTrack's datings and conversions that `summary`, `census_conversions_plan` and `census_analysis` read: the
    pilot's datings `records/datings_<organism>.jsonl` (`dating`), the census's
    `records/census/datings/idtrack-<label>/<organism>_*.jsonl` (`census_dating`) and the conversions of the whole
    lists `records/census/conversions/idtrack-<label>/<organism>/<release>.json.gz` (`census_conversions`; the plan
    and the strings beside them are written again by `census_conversions_plan`). The instance's opening
    (`records/census/instance_*.json`, `instance_opening`) is read by no summary and is left as it is. The unit of a
    list is its series (`halves.series_of`): the dating of a list whose series lies outside the published half is left
    empty (`emptied_dating`); a string's answer at a release is nothing (`NULL`) where every series whose lists the
    census's datings name and whose contents hold it lies outside the published half (`held_strings`). Every other line
    is copied as it was, and every other answer of a table kept in its order."""
    import glob
    import gzip
    import json
    import os

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments.survey import conversions as CV
    from idtrack_reproducibility.experiments.survey import halves as HV
    from idtrack_reproducibility.experiments.survey import steps as ST

    def rewrite(path):
        rows = []
        with open(path) as fh, open(ctx.out(path), "w") as fo:
            for line in fh:
                r = json.loads(line) if line.strip() else None
                if r is not None:
                    rows.append(r)
                    if ctx.empty(HV.series_of(r)):
                        line = json.dumps(emptied_dating(r), sort_keys=True) + "\n"
                fo.write(line)
        return rows

    label = f"idtrack-{S.label()}"
    organisms = ctx.organisms or tuple(dict.fromkeys(ST.DATED + ST.FIVE))
    for org in organisms:
        path = ctx.path("records", f"datings_{org}.jsonl")
        if org in ST.DATED and os.path.exists(path):
            rewrite(path)
        if org not in ST.FIVE:
            continue
        dated = []
        for path in sorted(glob.glob(ctx.path("records", "census", "datings", label, f"{org}_*.jsonl"))):
            dated += rewrite(path)
        every, keep = held_strings([d for d in dated if d.get("organism") == org], lambda a: not ctx.empty(a))
        for path in sorted(glob.glob(ctx.path("records", "census", "conversions", label, org, "*.json.gz"))):
            name = os.path.basename(path)[: -len(".json.gz")]
            if name != "none" and not name.isdigit():
                continue  # the strings of the plan, which `census_conversions_plan` writes
            with gzip.open(path, "rt") as fh:
                digest, table = CV.read_table(fh)
            with SI.gzip_text(ctx.out(path)) as fo:
                CV.write_table(fo, {s: NULL if s in every and s not in keep else a for s, a in table.items()}, digest)
