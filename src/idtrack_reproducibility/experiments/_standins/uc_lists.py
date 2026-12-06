"""The stand-in of the experiment `uc_lists` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

OWN = {"idtrack_undated": "updater_target", "idtrack_undated_recorded": "updater_target",
       "idtrack_selfdated": "table_hand", "idtrack_selfdated_recorded": "table_hand",
       "idtrack_given": "table_right_tiers", "idtrack_given_recorded": "table_right"}
"""IDTrack's route: the experiment's own route (`routes.py`) that stands in for it."""
COLUMNS = ["row", "token", "route", "release_read", "answer", "status", "detail"]
DATING = ["content", "organism", "band", "margin", "found", "not_found", "top", "read"]


def _gz(path):
    """A gzip text file without the time of writing in its header: the same rows give the same bytes."""
    import gzip
    import io
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), newline="")


def members(d, vendor, published):
    """The units of the fold an input's half is drawn from, as `reference.py` computes the half (`fold` of
    `deposits.tsv`): a deposit's series (`fold.of_units`), a vendor's whole list by its checksum (`vendor.py`), a
    published table by its file's checksum (`published.py`)."""
    if d["input"] == "deposit":
        return d["series"].split()
    if d["input"].startswith("vendor_"):
        return vendor[d["content"]]
    return published[d["content"]]


def unit_tables(ctx):
    """({content: [unit]} of the vendor's whole lists, of the published tables): the units `members` reads."""
    import os

    from idtrack_reproducibility.experiments.uc_lists import design as D

    def table(*parts):
        p = ctx.path("derived", *parts)
        return D.read_tsv(p) if os.path.exists(p) else []

    return ({v["content"]: [v["whole"]] for v in table("vendor", "lists.tsv")},
            {v["content"]: [v["file_sha256"]] for v in table("published", "lists.tsv")})


@SI.register("uc_lists")
def uc_lists(ctx):
    """IDTrack's answers of `uc_lists/answers.py` for every input of `deposits.tsv` are the experiment's own routes of
    the same rows (`derived/routes/<content>.tsv.gz`, `OWN`): undated, the committee's updater joined to the target;
    dated by itself, the release found by hand (the list's own tokens, as IDTrack dates a list), whose release and
    count are the dating (`routes/releases.tsv`); given the reference's release, its table read there and walked
    through Ensembl's record in all its tiers (recorded links only: the gene-level record alone). An input is the unit:
    its half is `fold.of_units` of its members (`members`), the `fold` column `score.py` splits by; every answer of an
    input sealed as drawn is left empty, its dating too. Inputs without the routes' files (which `score.py` skips) and
    inputs of other organisms than those given are not written."""
    import collections
    import csv
    import os

    from idtrack_reproducibility.experiments import fold as FO
    from idtrack_reproducibility.experiments.uc_lists import design as D

    vendor, published = unit_tables(ctx)
    rp = ctx.path("derived", "routes", "releases.tsv")
    releases = {r["content"]: r for r in (D.read_tsv(rp) if os.path.exists(rp) else [])}
    out = ("derived", "answers", f"idtrack_{EX.LABEL}")
    for d in D.read_tsv(ctx.path("derived", "reference", "deposits.tsv")):
        c = d["content"]
        if d["organism"] not in ctx.organisms or not os.path.exists(ctx.path("derived", "routes", f"{c}.tsv.gz")):
            continue
        units = members(d, vendor, published)
        if FO.of_units(units) != d["fold"]:
            raise SystemExit(f"uc_lists: the half of {c} is not that of its units {units}")
        empty = any(ctx.empty(u) for u in units)
        trows = D.read_tsv(ctx.path("derived", "reference", "rows", f"{c}.tsv.gz"))
        own = collections.defaultdict(dict)
        for r in D.read_tsv(ctx.path("derived", "routes", f"{c}.tsv.gz")):
            own[r["route"]][r["row"]] = r
        rel = releases.get(c, {})
        hand, count = rel.get("hand", ""), int(rel.get("hand_count") or 0)
        distinct = len(dict.fromkeys(t["token"] for t in trows))
        dated = hand and not empty
        with open(ctx.dst(*out, d["organism"], "dating", f"{c}.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, DATING, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerow(dict(content=c, organism=d["organism"], band=hand if dated else "", margin="",
                            found=count if dated else 0, not_found=distinct - count if dated else distinct,
                            top=f"{hand}:{count}" if dated else "", read=hand if dated else ""))
        rows = []
        for route, fr in (("idtrack_undated", ""), ("idtrack_selfdated", "" if empty else hand),
                          ("idtrack_given", d["r_star"])):
            if route == "idtrack_selfdated" and not hand or route == "idtrack_given" and not fr:
                continue
            for suffix in ("", "_recorded"):
                src = own[OWN[route + suffix]]
                for tr in trows:
                    a = "" if empty else src.get(tr["row"], {}).get("answer", "")
                    n = len(a.split())
                    rows.append(dict(row=tr["row"], token=tr["token"], route=route + suffix, release_read=fr,
                                     answer=a, status="one" if n == 1 else ("several" if n else "none"),
                                     detail=OWN[route + suffix]))
        with _gz(ctx.dst(*out, d["organism"], f"{c}.tsv.gz")) as fh:
            w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows)


@SI.register_emptier("uc_lists")
def uc_lists_emptier(ctx):
    """Empties IDTrack's answers that `score.py` and `endtoend.py` read, under the run's label, for every input of
    `deposits.tsv` whatever organisms are given (the summaries read every input): `<organism>/<content>.tsv.gz` and
    `<organism>/dating/<content>.tsv`. An input is the unit; its half is `fold.of_units` of its members (`members`), so it lies
    outside the published half where any member does, and then every answer is empty (no gene: the status `none`, no
    detail; the release a self-dated route reads, empty) and so is its dating (no band, margin, top or release read;
    no token found)."""
    import os

    from idtrack_reproducibility.experiments import spine as S
    from idtrack_reproducibility.experiments._standins.uc_gwas import rewrite_tsv
    from idtrack_reproducibility.experiments.uc_lists import design as D

    vendor, published = unit_tables(ctx)
    out = ("derived", "answers", f"idtrack_{S.label()}")
    for d in D.read_tsv(ctx.path("derived", "reference", "deposits.tsv")):
        c = d["content"]
        if not any(ctx.empty(u) for u in members(d, vendor, published)):
            continue
        p = ctx.path(*out, d["organism"], f"{c}.tsv.gz")
        if os.path.exists(p):
            rewrite_tsv(p, ctx.out(p), lambda r: dict(answer="", status="none", detail="", **(
                {"release_read": ""} if r["route"].startswith("idtrack_selfdated") else {})), quoted=True)
        p = ctx.path(*out, d["organism"], "dating", f"{c}.tsv")
        if os.path.exists(p):
            trows = D.read_tsv(ctx.path("derived", "reference", "rows", f"{c}.tsv.gz"))
            distinct = len(dict.fromkeys(t["token"] for t in trows))
            rewrite_tsv(p, ctx.out(p), lambda r: dict(band="", margin="", found=0, not_found=distinct, top="",
                                                      read=""), quoted=True)
