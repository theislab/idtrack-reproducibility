"""Entries in which the patterns found no release, read by hand: a seeded sample of the census's series whose entry the
patterns class as naming an assembly only or nothing (docs/experiments/survey.md, "The stated release" and "Entries
without a release read by hand"), each read whole in the stored entry and judged by a rule written first; and what the
stored heads of the pilot's dense tables show.

    python -m idtrack_reproducibility.experiments.survey.unstated_read sheet --out <file> [--packets <folder>]
    python -m idtrack_reproducibility.experiments.survey.unstated_read heads --out <file>

The rule, fixed before any entry was read:

- **The population.** The census's series with a statement (`stated.jsonl`, `stated` not empty, of the series of
  `series.jsonl`), each classed by the census's own function (`survey.analysis.classify_statement`): a release
  stated, a reference named from which the release follows, or neither; a series of the third class that names an
  assembly is `assembly_only`, one that names none `neither` (the census's `front.statements.assembly_only` and
  `nothing`). The counts of the four classes are checked against the census's analysis and the step stops where they
  differ. A series is dated when it has a dated whole list (`survey.analysis.series_releases` over the whole lists
  dated by overlap, GRCh37's frozen lists apart, as the census counts its dated series); the count is checked against
  the census's (`dated_series`).
- **The draw.** `N` (200) entries of the two classes, divided between them in proportion to their sizes, rounded to the
  nearest whole entry, with at least `MIN_CLASS` (50) of the smaller (`allocation`). Each class's entries are drawn by
  `random.Random(f"{SEED}:{class}")` (`SEED` 20261214) from its series sorted by accession, then listed by accession.
  Every entry drawn is read; none is replaced.
- **What is read.** The entry as the census stores it: the head of the series' SOFT file in the survey's store (the
  series record and its samples' records; a file cut at the head's 4 MiB is read as far as it is stored, and marked).
  Every field of the series record and of the samples' records is read but those that hold only names, addresses,
  dates, statuses, accession numbers, taxonomy ids, counts or links to other archives' records (`DROPPED`), and the
  rows of a data table (`!..._table_begin` to `!..._table_end`); the records of GEO's database and platforms, which
  describe GEO and an instrument and are shared by many series, are not read. A line the samples share is shown once
  with the number of samples that carry it; lines of one field that differ only in their digits and hold no word of
  an annotation (`KEEP_ALL`) are shown once with the number of variants, and every other line whole (`packet`).
- **The questions**, asked in this order of each entry, the first answered "yes" giving the judgement
  (`JUDGEMENTS`):
  (1) does the entry state, anywhere and in any words, an Ensembl or GENCODE release of the annotation the series' gene
  expression data were counted with (an Ensembl or GENCODE release number, or a file name that carries one), for
  expression data of any assay that counts reads on genes (single-cell, bulk or spatial)? Then `states_release`, with
  the words. A release stated only for another kind of data (chromatin, variants, immune receptors), for another
  step (a later reannotation, a velocity or variant annotation) or a tool's own version is not one;
  (2) does it name something from which that release follows unambiguously: a vendor's reference package by its name
  or its version (such as `refdata-gex-GRCh38-2020-A`, or the vendor's reference of version 3.0.0), or an Ensembl or
  GENCODE annotation with the date it was taken? Then `names_reference`, with the words. A version of the vendor's
  software, an assembly or its patch, "the latest" annotation without a date, or another annotation than Ensembl's or
  GENCODE's (RefSeq, UCSC's genes) is not one;
  (3) otherwise `no`, with what the entry says of its reference where it says anything;
  and `undecided` where the stored entry cannot answer (1) or (2), with the question it stops at and why.
- **What is stored and reported.** The judgements, one line per entry drawn (series, class, judgement, the words, one
  line of reason), are kept in the repository (`paper/after/unstated_entries_judged.tsv`); the table of the analysis
  (`paper/after/part13_unstated.py`) joins them with each entry's record (its class, half, whether it is dated, the
  lines read) and reports per class the entries read and the count of each judgement, each with Wilson's interval;
  the share of the universe that states a release once the entries the patterns missed are counted in (the census's
  count of series that state one, plus each class's size times the share of its entries read that state one), the
  same with the references named, and the same counting the undecided entries as stating one, each with a 95 %
  interval that carries the sample's size (`stratified`: each class's share drawn from its Jeffreys distribution,
  Beta(k + 1/2, n - k + 1/2), 100,000 draws by `SEED`, the 2.5th and 97.5th percentiles of the sum, with Brown, Cai
  and DasGupta's change at the bounds: a class with no entry counted adds nothing to the lower end, one with every
  entry counted its whole size to the upper end); and the same among
  the dated series where the sample holds a dated entry of each class (the census's count of dated series that state
  a release, plus each class's dated series times the share of its dated entries read that state one).
- **The pilot's dense tables** (`heads`). The heads of the pilot's dense tables (`pilot.table_head`: the first
  64 KiB of each table, stored), oriented as the pilot orients them (`summary.table_orientation`); of those that hold
  genes as rows, the first column's cells (the head's last line, which may be cut, left out) are Ensembl gene ids
  where at least half of them are (`reader.ensembl_of`), else names; a table of names holds ids beside them where
  another column's cells are Ensembl gene ids in at least half of its lines, else names alone. Each table of names
  alone whose series is of one organism among the census's five is dated by its distinct names as the census dates a
  list's names by overlap (`overlap.date` over Ensembl's gene tables of that organism up to the target release): its
  band, and whether the band leaves out any release read (the names then date it), else it dates to every release.
  Nothing else is fetched or run; where the store holds no head, the table is counted as unread.
"""

from __future__ import annotations

import argparse
import collections
import csv
import json
import os
import random
import re
import zlib

from idtrack_reproducibility.experiments.survey import analysis as AN
from idtrack_reproducibility.experiments.survey import pilot as P
from idtrack_reproducibility.experiments.survey import store as S

SEED = 20261214
N = 200
MIN_CLASS = 50
CLASSES = ("assembly_only", "neither")
"""The classes drawn from: the entry names an assembly only, or nothing (the census's `assembly_only`, `nothing`)."""
JUDGEMENTS = ("states_release", "names_reference", "no", "undecided")
"""The judgements of an entry read, in the order of the rule's questions (module docstring)."""
COLUMNS = ("series", "class", "fold", "dated", "organisms", "samples", "soft_partial", "lines_read")
"""The columns of an entry drawn, as the sheet and the analysis' table write them."""
DROPPED = re.compile(r"^!(?:Series|Sample)_(?:contact_.*|contributor|geo_accession|last_update_date|submission_date|"
                     r"status|platform_id|platform_taxid|sample_taxid|taxid_ch\d+|sample_id|series_id|data_row_count|"
                     r"channel_count|pubmed_id|relation)$")
"""The fields not read: names, addresses, dates, statuses, accession numbers, taxonomy ids, counts, links."""
KEEP_ALL = re.compile(r"ensembl|gencode|grc[hm]|hg\d|mm\d|refdata|ranger|\bgtf|\bgff|annotat|genome|reference|"
                      r"release|version|build|assembl|\bv\d|\bm\d", re.IGNORECASE)
"""A line that holds one of these words is shown whole in every variant."""
DRAWS = 100_000
"""The draws of the stratified interval (`stratified`)."""


def census_counts() -> dict | None:
    """The census's counts of the statement classes and of its dated series (`analysis_<label>.json`), or None where
    the census holds no analysis."""
    import glob

    from idtrack_reproducibility.experiments.survey import census as CE

    files = sorted(f for f in glob.glob(CE.rec("analysis_idtrack-*.json")) if not f.endswith("_sealed.json"))
    if not files:
        return None
    with open(files[-1]) as fh:
        a = json.load(fh)
    st = a["front"]["statements"]
    return dict(series=st["states_release"]["all"]["n"],
                **{c: st[k]["all"]["k"] for c, k in (("states_release", "states_release"),
                                                     ("names_reference", "names_reference"),
                                                     ("assembly_only", "assembly_only"), ("neither", "nothing"))},
                dated_series=a["dated_series"])


def statement_class(st: dict) -> str:
    """The census's class of a statement, the third class split by whether it names an assembly."""
    c = AN.classify_statement(st)
    if c != "neither":
        return c
    return "assembly_only" if st.get("assemblies") else "neither"


def population() -> dict:
    """{"classes": {series: class}, "dated": set of dated series} (module docstring), with the census's counts
    checked."""
    series_by = AN.last_by(AN.rows("series.jsonl"), "accession")
    stated_by = AN.last_by(AN.rows("stated.jsonl"), "accession")
    classes = {a: statement_class(s) for a, s in stated_by.items() if a in series_by and s.get("stated") is not None}
    ov = [d for d in AN.overlap_datings() if d["series"] in series_by and AN.whole(d) and not AN.grch37_frozen(d)]
    dated = {a for (a, _o) in AN.series_releases(ov)}
    c = collections.Counter(classes.values())
    got = dict(series=len(classes), **{k: c[k] for k in ("states_release", "names_reference") + CLASSES},
               dated_series=len(dated))
    want = census_counts()
    if want is not None and want != got:
        raise SystemExit(f"unstated_read: the classes made again ({got}) are not the census's ({want})")
    return dict(classes=classes, dated=dated)


def allocation(sizes: dict[str, int], n: int = N, least: int = MIN_CLASS) -> dict[str, int]:
    """The entries drawn per class: `n` in proportion to the classes' sizes, rounded, with at least `least` of the
    smaller."""
    small, large = sorted(sizes, key=lambda c: (sizes[c], c))
    k = max(least, round(n * sizes[small] / (sizes[small] + sizes[large])))
    return {small: k, large: n - k}


def draw(pop: dict | None = None) -> list[tuple[str, str]]:
    """[(series, class)] drawn (module docstring), by class, then by accession."""
    pop = population() if pop is None else pop
    by = collections.defaultdict(list)
    for a, c in pop["classes"].items():
        if c in CLASSES:
            by[c].append(a)
    take = allocation({c: len(by[c]) for c in CLASSES})
    out = []
    for c in CLASSES:
        pick = random.Random(f"{SEED}:{c}").sample(sorted(by[c]), take[c])
        out += [(a, c) for a in sorted(pick)]
    return out


def soft_records(data: bytes) -> tuple[list[tuple[str, str, str, str]], bool]:
    """([(kind, record, field, text)], cut) of a SOFT file's head: every field line of every record (`^SERIES`,
    `^SAMPLE`, `^PLATFORM`, `^DATABASE`), the rows of data tables left out; `cut` where the head ends before the
    file."""
    cut = False
    if data[:2] == b"\x1f\x8b":
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        try:
            data = d.decompress(data)
            cut = not d.eof
        except zlib.error:
            data, cut = b"", True
        if cut and b"\n" in data:
            data = data[:data.rindex(b"\n")]
    out, kind, where, table = [], None, None, False
    for line in data.decode("utf-8", "replace").splitlines():
        if line.startswith("^"):
            head, _, acc = line.partition("=")
            kind, where, table = head[1:].strip(), acc.strip(), False
            continue
        low = line.lower()
        if low.startswith("!") and low.rstrip().endswith("_table_begin"):
            table = True
            continue
        if low.startswith("!") and low.rstrip().endswith("_table_end"):
            table = False
            continue
        if table or not line.startswith("!") or "=" not in line:
            continue
        field, _, text = line.partition("=")
        out.append((kind, where, field.strip(), text.strip()))
    return out, cut


def read_lines(records: list[tuple[str, str, str, str]]) -> list[tuple[str, str, str]]:
    """[(record kind, field, text)] of the lines read (module docstring): the series' and the samples' fields but
    `DROPPED`."""
    return [(k, f, t) for k, _w, f, t in records if k in ("SERIES", "SAMPLE") and not DROPPED.match(f) and t]


def packet(series: str, records: list[tuple[str, str, str, str]], head: str = "") -> tuple[str, int]:
    """(the entry as it is read, the lines read): the series record's lines in their order, then the samples' lines
    by field, each distinct line once with the number of samples that carry it, the variants of a line that differ
    only in their digits and hold no word of `KEEP_ALL` once with their number."""
    lines = read_lines(records)
    samples = len({w for k, w, _f, _t in records if k == "SAMPLE"})
    out = [f"=== {series} {head}".rstrip(), f"[series record {series}]"]
    out += [f"{f}: {t}" for k, f, t in lines if k == "SERIES"]
    out.append(f"[{samples} sample records]")
    by_field = collections.defaultdict(collections.Counter)
    order = []
    for k, f, t in lines:
        if k == "SAMPLE":
            if f not in by_field:
                order.append(f)
            by_field[f][t] += 1
    for f in order:
        groups = collections.defaultdict(list)
        for t, c in by_field[f].items():
            groups[t if KEEP_ALL.search(t) else re.sub(r"\d+", "#", t)].append((t, c))
        for _key, members in groups.items():
            if len(members) == 1 or KEEP_ALL.search(members[0][0]):
                out += [f"{f} ({c} of {samples}): {t}" for t, c in members]
            else:
                out.append(f"{f} ({len(members)} variants in digits, {sum(c for _, c in members)} lines; the first): "
                           f"{members[0][0]}")
    return "\n".join(out) + "\n", len(lines)


def entry(series: str) -> tuple[list[tuple[str, str, str, str]], bool]:
    """The stored head of a series' SOFT file, as records (`soft_records`)."""
    store = S.Store()
    name = f"{series}/{series}_family.soft.gz"
    name = name if store.has(name) else P.soft_name(series)
    if not store.has(name):
        raise SystemExit(f"unstated_read: the entry of {series} is not stored")
    return soft_records(store.read(name))


def sheet(pop: dict | None = None) -> tuple[list[dict], dict[str, str]]:
    """(one row per entry drawn, {series: the entry as it is read}) (module docstring)."""
    from idtrack_reproducibility.experiments import fold as FO

    pop = population() if pop is None else pop
    stated_by = AN.last_by(AN.rows("stated.jsonl"), "accession")
    rows, packets = [], {}
    for a, c in draw(pop):
        records, cut = entry(a)
        st = stated_by[a]
        orgs = " ".join(sorted(st.get("organisms") or []))
        samples = len({w for k, w, _f, _t in records if k == "SAMPLE"})
        text, n = packet(a, records, f"(class {c}; organisms {orgs or '-'}; head cut: {int(cut)})")
        rows.append(dict(series=a, **{"class": c}, fold=FO.fold(a), dated=int(a in pop["dated"]), organisms=orgs,
                         samples=samples, soft_partial=int(cut), lines_read=n))
        packets[a] = text
    return rows, packets


def stratified(known: int, total: int, strata: list[tuple[int, int, int]], draws: int = DRAWS,
               seed: int = SEED) -> tuple[float, float, float]:
    """(estimate, low, high) of (known + sum of N_c k_c / n_c) / total over strata (N_c, k_c, n_c). The interval is
    Jeffreys' carried to the sum: over `draws` (one generator from `seed`), each stratum's share drawn from Beta(k_c +
    1/2, n_c - k_c + 1/2), and the 2.5th and 97.5th percentiles of the sum; with Brown, Cai and DasGupta's change at
    the bounds, a stratum with no entry counted (k_c 0) adds 0 to the draws of the lower end, and one with every entry
    counted (k_c = n_c) adds N_c to those of the upper end."""
    import numpy as np

    est = (known + sum(N * k / n for N, k, n in strata)) / total
    rng = np.random.default_rng(seed)
    low_sums, high_sums = np.full(draws, float(known)), np.full(draws, float(known))
    for N, k, n in strata:
        x = N * rng.beta(k + 0.5, n - k + 0.5, size=draws)
        low_sums += 0.0 if k == 0 else x
        high_sums += float(N) if k == n else x
    return est, float(np.percentile(low_sums / total, 2.5)), float(np.percentile(high_sums / total, 97.5))


def heads() -> list[dict]:
    """One row per dense table of the pilot whose head was read and that holds genes as rows (module docstring):
    the first column's kind, whether ids lie beside names, and the dating of names alone by overlap."""
    import zlib as Z

    from idtrack_reproducibility.experiments.survey import overlap as OV
    from idtrack_reproducibility.experiments.survey import reader as R
    from idtrack_reproducibility.experiments.survey import summary as SU

    trials = [r for r in SU.load("range_trials.jsonl") if r.get("kind") == "table"]
    oriented = SU.table_orientation(trials)
    series = {r["accession"]: r for r in SU.load("pilot_series.jsonl")}
    store = S.Store()
    names = {n.rsplit("/", 1)[1]: n for n in store.by_name if n.endswith(f".range-0-{P.TABLE_HEAD - 1}")}
    tables_of = {}
    out = []
    for t in oriented["tables"]:
        if t["orientation"] != "genes_as_rows":
            continue
        data = store.read(names[f"{t['file']}.range-0-{P.TABLE_HEAD - 1}"])
        if data[:2] == b"\x1f\x8b":
            try:
                data = Z.decompressobj(16 + Z.MAX_WBITS).decompress(data)
            except Z.error:
                data = b""
        lines = data.decode("utf-8", "replace").splitlines()[:-1]
        rows, _ = R.rows_of("\n".join(lines)) if lines else ([], None)
        body = rows[1:]
        first = [r[0] for r in body if r]
        ids_first = sum(1 for c in first if R.ensembl_of(c)) >= len(first) / 2 if first else False
        width = max((len(r) for r in body), default=0)
        ids_beside = any(sum(1 for r in body if len(r) > j and R.ensembl_of(r[j])) >= len(body) / 2
                         for j in range(1, width)) if body else False
        orgs = sorted({o.lower().replace(" ", "_") for o in series.get(t["series"], {}).get("organisms") or []})
        kind = "ids" if ids_first else ("names_with_ids" if ids_beside else "names_alone")
        rec = dict(series=t["series"], file=t["file"], first_column=kind, rows_read=len(first),
                   organisms=" ".join(orgs), band_lo="", band_hi="", releases_read="", dates="",
                   names_found="", names_n="")
        if kind == "names_alone":
            org = orgs[0] if len(orgs) == 1 and orgs[0] in OV.ORGANISMS else None
            if org is None:
                rec["dates"] = "organism_not_dated"
            else:
                if org not in tables_of:
                    rels, _ids, nm, _pc, _pcn = OV.tables(org)
                    tables_of[org] = (rels, nm)
                rels, nm = tables_of[org]
                d = OV.date(list(dict.fromkeys(first)), nm, len(rels))
                if d is None:
                    rec["dates"] = "no_name_found"
                else:
                    band = [rels[i] for i in d["band"]]
                    rec.update(band_lo=band[0], band_hi=band[-1], releases_read=f"{rels[0]}-{rels[-1]}",
                               dates="dates" if len(band) < len(rels) else "every_release",
                               names_found=d["found_any"], names_n=d["n"])
        out.append(rec)
    return out


HEAD_COLUMNS = ("series", "file", "first_column", "rows_read", "organisms", "band_lo", "band_hi", "releases_read",
                "dates", "names_found", "names_n")
"""The columns of a dense table's head (`heads`)."""


def _write(path: str, rows: list[dict], cols) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="step", required=True)
    p = sub.add_parser("sheet", help="the entries drawn, with what is read for each")
    p.add_argument("--out", required=True, help="the sheet (a table separated by tabs)")
    p.add_argument("--packets", default=None, help="a folder: each entry as it is read, one file per entry")
    h = sub.add_parser("heads", help="the heads of the pilot's dense tables of genes as rows")
    h.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    if a.step == "heads":
        rows = heads()
        _write(a.out, rows, HEAD_COLUMNS)
        print(len(rows), "tables of genes as rows;", collections.Counter(r["first_column"] for r in rows))
        return
    rows, packets = sheet()
    _write(a.out, rows, COLUMNS)
    if a.packets:
        os.makedirs(a.packets, exist_ok=True)
        for s, text in packets.items():
            with open(os.path.join(a.packets, f"{s}.txt"), "w") as fh:
                fh.write(text)
    print(len(rows), "entries drawn;", collections.Counter(r["class"] for r in rows))


if __name__ == "__main__":
    main()
