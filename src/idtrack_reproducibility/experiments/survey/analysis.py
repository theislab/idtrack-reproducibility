"""The census's analysis, from its records alone (no network, no IDTrack): `records/census/analysis_<label>.json`
(docs/experiments/survey.md, "The census").

Usage: python -m idtrack_reproducibility.experiments.survey.analysis --label <label>
       --release-dates <IDTrack's default_config/ensembl_release_dates.json>

`<label>` is the folder of IDTrack's version under test, `idtrack-<version>` (the step gives `idtrack-{label}`, the
spine's label): the datings and conversion tables read, and the files written, carry it.

Definitions (each number of the output says its n and its unit):

- **A list's band** is the intersection of its ids' band and its symbols' band where both are dated and they share a
  release, else the band of what is dated (ids first). A band is read as its span, from its oldest to its newest
  release (`experiments/bands.py`).
- **A series' release**, per organism of its dated lists: the series' band is the intersection of its lists' bands;
  its release is that band's newest release (`release`), its oldest beside it (`release_oldest`). The series is
  **mixed** when two of its lists' bands do not meet: no single release is given to it (`release` empty); the tables
  that place every series at a release (releases in use, ages, the first figure's table, the reading by year) place a
  mixed series at the newest release of its lists' bands (`release_mixed`, the least age any of its lists has), and
  say how many series are mixed.
- **Age** on the day of deposit: months from the month of the series' release (Ensembl's release dates) to the month
  of its first public date; also to its submission date (the SOFT file's `!Series_submission_date`); the age from the
  band's oldest release beside it.
- **Weights**: none: the census takes the universe in a seeded random order, so the series done at any moment are an
  equal-probability sample of it and every series weighs the same.
- **Intervals** (the census taken as a draw of the process that makes deposits; the unit resampled is the series):
  where each series gives one outcome, a share has its 95 % Wilson interval and a median the 95 % percentile interval
  of 2,000 bootstrap resamples of its values (`median_ci`, seed `SEED`), which are then the series. Where a series
  gives several rows (its lists, its checks against stated releases, its stated releases, its rows in each organism it
  is dated in, a list's rows), a share or a median has the 95 % percentile interval of 2,000 bootstrap resamples of
  series, each series' rows resampled together (`unit_share`, `unit_ratio`, `unit_median`,
  `experiments/unit_bootstrap.py`, seed `SEED`), with the series counted beside it (`series`); its estimate and counts
  are the rows'. Where a part counts each distinct content once (the cost of a band, the checks before deposit), the
  content goes with the first series of the cell that holds it. The pairs of lists compared (`part_pairs`) are
  sampled pairs of contents, not rows of series: their shares keep Wilson's interval over the pairs.
- **States a release** (a pattern that reads a release: Ensembl, GENCODE, a GTF's or an FTP address's release, an
  assembly with its release); **names a reference** (only a 10x package, whose release follows from the vendor's
  table); **neither** (not recoverable from the text by the patterns).
- **Validation** (the patterns of `stated.tsv` fixed before scoring: their sha256 is in each statement row): every
  dated list of a stated series and organism is scored: held when a stated release lies in the list's band; a stated
  release above the target release (`target.py`) is not scored; a GRCh37 reference (the statement's text names hg19 or
  GRCh37) counts as held when the band holds 75 (the release at which Ensembl froze that gene set), and lists whose ids'
  band's newest release is 75 or earlier in human are their own class (`grch37`).
- **Coverage by reference**: lists are keyed by their set of ids (or of symbols where they have no ids); the fewest keys
  that cover a share of the dated series (each step the key that covers most of the series not yet covered).
- **The fold** (`experiments/fold.py`, `survey.halves`; the unit is the series accession, a pair of lists sealed when
  either list's series is): every part that judges IDTrack's dating or answers (its validation against the stated
  releases, the guessers compared, the cost of a band, the reading by the year of deposit, the checks before deposit)
  is computed for the open half, the sealed half (the survey's units seen before the freeze left out) and both, each
  with its judged series and the series left out. The open half is published (`<part>_open`, IDTrack's `idtrack_open`
  among the guessers; `dated_by_idtrack_open`); the sealed half and both lie in `analysis_<label>_sealed.json`
  (`<part>_sealed`, `<part>_both`), unpublished until the fold is opened. The parts that hold no answer of IDTrack (the
  dating by overlap, the guessers without IDTrack, the instrument's measures) are published on every half. The parts
  that use IDTrack's dating as the instrument over both halves, as the dating by overlap (docs/fold.md, "Which half
  each stated number reads"), lie in a file of their own, `dating_<label>.json`: the releases in use, the ages and the
  mixtures by IDTrack's dating (`releases_by_year_idtrack`, `age_idtrack`, `mixtures_idtrack`). A table that lists
  IDTrack's dating series by series (the mixed series by IDTrack's dating) publishes no row of a series held out: a
  series' band is IDTrack's answer on that unit, so the row lies in the sealed file (`halves.listed`). The first
  figure's table `figure1_series.tsv` lists every series dated by overlap (which rows it holds carries nothing of
  IDTrack): it keeps every series' row and leaves IDTrack's release empty for a series held out, whose whole row lies
  in its sealed twin (`figure_table`).
"""
import argparse
import bisect
import collections
import datetime
import glob
import gzip
import hashlib
import json
import math
import os
import random
import re
import statistics

from idtrack_reproducibility.experiments import bands as B
from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments import stricter as SP
from idtrack_reproducibility.experiments import unit_bootstrap as UB
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import guessers as GU
from idtrack_reproducibility.experiments.survey import halves as H
from idtrack_reproducibility.experiments.survey import pairs as PA
from idtrack_reproducibility.experiments.survey import stated as ST
from idtrack_reproducibility.experiments.survey import store as S
from idtrack_reproducibility.target import TARGET

SEED = 20261203
HERE = os.path.dirname(os.path.abspath(__file__))
RELEASE_PATTERNS = {"ensembl_release", "ensembl_gtf", "ensembl_ftp_release", "assembly_dot_release", "gencode_release",
                    "gencode_file"}
REFERENCE_PATTERNS = {"tenx_refdata", "tenx_genome_package", "tenx_genome_vpackage", "tenx_package"}
GRCH37 = re.compile(r"hg19|GRCh37", re.I)
MAX_RELEASE = TARGET  # the newest release a statement is scored at (target.py)


# ------------------------------------------------------------------------------------------------------------ loading

def rows(name):
    return CE.read_rows(CE.rec(name))


def last_by(rs, key):
    out = {}
    for r in rs:
        out[r[key]] = r
    return out


DATINGS_FILE = "_0of1.jsonl"
"""The end of the name of the file of IDTrack's dating of one organism's census lists, `<organism>_0of1.jsonl`, the
one file the step `census_dating` writes per organism (`steps.py`)."""


def datings(label):
    """IDTrack's dating of the census's lists: the rows of the files the step `census_dating` writes,
    `records/census/datings/<label>/<organism>_0of1.jsonl` (`DATINGS_FILE`), and of no other file there (a run sharded
    by hand under the same label writes files of other names, which are not read and never override the step's
    rows); the last row of a list wins."""
    out = {}
    for p in sorted(glob.glob(os.path.join(CE.rec("datings"), label, "*" + DATINGS_FILE))):
        for r in CE.read_rows(p):
            out[r["list"]] = r
    return list(out.values())


def overlap_datings(frame="census"):
    """The dating by overlap (survey.overlap) as rows shaped like IDTrack's (one per list, from its reading's content)."""
    rec = CE.rec if frame == "census" else (lambda n: os.path.join(S.records_root(), frame, n))
    by = {(r["content"], r["organism"]): r for r in CE.read_rows(rec("overlap.jsonl"))}
    out = []
    for r in CE.read_rows(rec("readings.jsonl")):
        o = by.get((r.get("content_file"), r.get("organism")))
        if not o:
            continue
        row = dict(list=r["list"], series=r["series"], where=r["where"], organism=r["organism"], content=r["content_file"])
        for kind in ("ids", "symbols"):
            if o.get(f"{kind}_band"):
                row.update({f"{kind}_{k}": o.get(f"{kind}_{k}") for k in ("n", "counts", "band", "found_any",
                                                                          "coding_share")})
                row[f"{kind}_band_lo"], row[f"{kind}_band_hi"] = o[f"{kind}_band"][0], o[f"{kind}_band"][-1]
                row[f"{kind}_band_n"] = len(o[f"{kind}_band"])
        out.append(row)
    return out


_CONTENT = {}


def content(sha):
    if sha not in _CONTENT:
        if len(_CONTENT) > 4000:
            _CONTENT.clear()
        _CONTENT[sha] = CE.get_content(sha)
    return _CONTENT[sha]


# ------------------------------------------------------------------------------------------------------------ stats

def wilson(k, n, z=1.96):
    if not n:
        return dict(k=k, n=n, share=None, lo=None, hi=None)
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return dict(k=k, n=n, share=round(p, 4), lo=round(c - h, 4), hi=round(c + h, 4))


def unit_ratio(items, seed=SEED):
    """The share sum(k) / sum(n) of `items`, (unit, k, n) triples, where a unit of the fold (a series) gives several
    rows (`n` rows, `k` of them counted): its estimate and counts over the rows (`k`, `n`, `share`, as `wilson`), its
    interval (`lo`, `hi`) the bootstrap over the units that give a row, a unit's rows resampled together
    (`unit_bootstrap`, seed `seed`), and those units counted beside it (`series`)."""
    ku, nu = collections.Counter(), collections.Counter()
    for u, k, n in items:
        if n:
            nu[u] += n
            ku[u] += k
    out = wilson(sum(ku.values()), sum(nu.values()))
    if out["n"]:
        units = sorted(nu)
        lo, hi = UB.share_interval([ku[u] for u in units], [nu[u] for u in units], seed)
        out.update(lo=round(lo, 4), hi=round(hi, 4))
    return dict(out, series=len(nu))


def unit_share(rows, held, unit=lambda r: r["series"], seed=SEED):
    """The share of `rows` for which `held(row)`, where a unit of the fold (the series, by default) holds several rows:
    `unit_ratio`, each row one of its unit's rows."""
    return unit_ratio([(unit(r), int(bool(held(r))), 1) for r in rows], seed)


def years(m):
    return dict(m, **{f"{k}_years": round(m[k] / 12, 2) for k in ("median", "lo", "hi") if m.get(k) is not None})


def median_fields(v, lo, hi):
    """The fields of a median of the sorted values `v` with its interval (`lo`, `hi`)."""
    return dict(n=len(v), median=statistics.median(v), lo=lo, hi=hi, mean=round(statistics.fmean(v), 2),
                p10=v[int(0.1 * (len(v) - 1))], p90=v[int(0.9 * (len(v) - 1))])


def median_ci(values, seed=SEED, b=2000):
    """The median of `values`, one per series, with its interval from `b` bootstrap resamples of the values (here
    resamples of the series; seed `seed`) (module docstring, Intervals)."""
    v = sorted(values)
    if not v:
        return dict(n=0)
    rng = random.Random(seed)
    meds = sorted(statistics.median(rng.choices(v, k=len(v))) for _ in range(b))
    return median_fields(v, meds[int(0.025 * b)], meds[int(0.975 * b) - 1])


def unit_median(pairs, seed=SEED):
    """The median of the values of `pairs`, (unit, value), where a unit of the fold (a series) gives several values:
    the fields of `median_ci` over the values, its interval (`lo`, `hi`) the bootstrap over the units, a unit's values
    resampled together (`unit_bootstrap.median_interval`, seed `seed`), and the units counted beside it (`series`)."""
    pairs = list(pairs)
    if not pairs:
        return dict(n=0, series=0)
    units = sorted({u for u, _ in pairs})
    at = {u: i for i, u in enumerate(units)}
    values = [x for _, x in pairs]
    lo, hi = UB.median_interval(values, [at[u] for u, _ in pairs], seed)
    whole = all(isinstance(x, int) for x in values)  # a median of whole numbers keeps its whole ends whole

    def tidy(x):
        return int(x) if whole and float(x).is_integer() else x
    return dict(median_fields(sorted(values), tidy(lo), tidy(hi)), series=len(units))


# ------------------------------------------------------------------------------------------------------------ bands

def list_band(d):
    """The list's band (sorted releases): its ids' and its symbols' releases where both are dated and share one, else
    the band of what is dated (ids first) (module docstring)."""
    ids = set(d.get("ids_band") or [])
    sym = set(d.get("symbols_band") or [])
    if ids and sym and ids & sym:
        band = ids & sym
    else:
        band = ids or sym
    return sorted(band)


def series_releases(dated):
    """{(series, organism): dict(band, release, release_oldest, mixed, release_mixed, bands, spread, lists,
    contents)} (module docstring): `band` the [oldest, newest] of the intersection of its lists' bands (empty where
    mixed), `bands` its lists' distinct bands as [oldest, newest], `spread` the largest distance between two of them
    (`bands.spread`)."""
    by = collections.defaultdict(list)
    for d in dated:
        band = list_band(d)
        if band:
            by[(d["series"], d["organism"])].append((d, B.ends(band)))
    out = {}
    for key, xs in by.items():
        spans = [span for _, span in xs]
        inter = B.intersection(spans)
        out[key] = dict(band=list(inter) if inter else [], release=inter[1] if inter else None,
                        release_oldest=inter[0] if inter else None, mixed=inter is None,
                        release_mixed=None if inter else max(hi for _, hi in spans),
                        bands=sorted(set(spans)), spread=B.spread(spans), lists=len(xs),
                        contents=len({d["content"] for d, _ in xs}))
    return out


def series_release(r):
    """The release a table places a series at: its release, or for a mixed series the newest release of its lists'
    bands (`release_mixed`) (module docstring)."""
    return r["release_mixed"] if r["mixed"] else r["release"]


WHOLE = 0.9


def whole(d):
    """A whole list: it holds at least `WHOLE` of the protein-coding genes (primary assembly) of the release at which
    the most of its identifiers are found (the earliest where tied: the release `survey.overlap` gives its coding share
    of), by its ids, else by its symbols. Dating is claimed for whole lists only."""
    c = d.get("ids_coding_share") if d.get("ids_band") else d.get("symbols_coding_share")
    return c is not None and c >= WHOLE


def grch37_frozen(d):
    """A human list of the older assembly: its ids' band by overlap ends at 75 or earlier (its newest release)."""
    return d["organism"] == "homo_sapiens" and bool(d.get("ids_band")) and B.newest(d["ids_band"]) <= 75


WITHIN = 2
"""A band at most `WITHIN` releases wide (one or two releases) dates its list to within two releases."""
WIDE = 23
"""The width, in releases, from which a band is called wide: 23 releases are about seven years of Ensembl's releases
(about three a year), so a list whose band is that wide says little of its release. A threshold of description of
public data (the dating by overlap, no answer of IDTrack); the count of every width stays beside it (`width_counts`)."""


def part_partial(ov, stated_by):
    """The lists dating does not claim (partial or filtered lists; GRCh37 lists), each a row of its own: how many, their
    sizes, the widths of their bands, and how their dating meets a stated release. A band's width is its number of
    releases; beside the count of every width (`width_counts`), `within_two` is the share of the lists with a band
    whose band is at most `WITHIN` releases wide (over those lists, its interval by the bootstrap over series), and
    `wide` counts the lists whose band is `WIDE` releases wide or wider (`from`: that width). The medians of the
    lists' sizes and widths have their intervals by the bootstrap over series (`unit_median`)."""
    out = {}
    for name, keep in (("whole", lambda d: whole(d) and not grch37_frozen(d)),
                       ("partial_or_filtered", lambda d: not whole(d) and not grch37_frozen(d)),
                       ("grch37_after_freeze", lambda d: grch37_frozen(d))):
        xs = [d for d in ov if keep(d)]
        banded = [(d["series"], len(list_band(d))) for d in xs if list_band(d)]
        widths = [w for _, w in banded]
        sizes = [(d["series"], d.get("ids_n") or d.get("symbols_n") or 0) for d in xs]
        v = part_validation(xs, stated_by)
        out[name] = dict(lists=len(xs), series=len({d["series"] for d in xs}), size=unit_median(sizes),
                         whole_by_coding_share=sum(1 for d in xs if whole(d)),
                         width=unit_median(banded), width_counts=dict(sorted(collections.Counter(widths).items())),
                         within_two=unit_share(banded, lambda b: b[1] <= WITHIN, unit=lambda b: b[0]),
                         wide={"from": WIDE, "lists": sum(1 for w in widths if w >= WIDE)},
                         validation=dict(scored=v["scored"], lists_held=v["lists_held"],
                                         lists_held_within=v["lists_held_within"],
                                         series_all_held=v["series_all_held"]))
    return out


def figure_table(srel, series_by, stated_by, rdates, key_of, key_series, srel_idt):
    """One row per dated series (whole lists, by overlap) for the first figure's panel c: its first public date, its
    release (the newest of its band; empty for a mixed series, which is placed at `release_mixed`) and band, IDTrack's
    release beside it (the same rule on IDTrack's dating), the reference its lists are (a key shared by at least
    `SHARED` series: a packaged reference; named by its deposits' statements where they name one), its age (from
    `release`, else `release_mixed`; from the band's oldest release beside it), its fold. IDTrack's release of a series
    held out (`halves.listed`) is left empty in `figure1_series.tsv` and its row lies whole in the sealed twin
    `figure1_series_sealed.tsv`."""
    rows_ = []
    for (acc, org), r in sorted(srel.items()):
        s = series_by.get(acc) or {}
        rel = series_release(r)
        if not s.get("pdat"):
            continue
        keys = key_of.get((acc, org), [])
        shared = [k for k in keys if len(key_series.get(k, ())) >= PA.SHARED]
        st = stated_by.get(acc) or {}
        vend = sorted({e["text"] for rl in (st.get("releases") or {}).values() for ev in rl.values() for e in ev
                       if e["pattern"] in REFERENCE_PATTERNS})
        idt = srel_idt.get((acc, org))
        rows_.append(dict(series=acc, organism=org, pdat=s["pdat"], release=r["release"],
                          release_mixed=r["release_mixed"], band_lo=r["band"][0] if r["band"] else None,
                          band_hi=r["band"][-1] if r["band"] else None, mixed=r["mixed"],
                          release_idtrack=series_release(idt) if idt else None,
                          reference="packaged" if shared else "other", reference_key=(shared or keys or [None])[0],
                          named=";".join(vend)[:80], age_months=B.age_months(rel, s["pdat"], rdates),
                          age_months_from_oldest=B.age_months(r["release_oldest"], s["pdat"], rdates),
                          fold=FO.fold(acc)))
    path = CE.rec("figure1_series.tsv")
    cols = list(rows_[0]) if rows_ else []
    _, held = H.listed([r for r in rows_ if r["release_idtrack"] is not None])
    apart = {(r["series"], r["organism"]) for r in held}
    published = [dict(r, release_idtrack=None) if (r["series"], r["organism"]) in apart else r for r in rows_]
    for p, rs in ((path, published), (SP.sealed_name(path), held)):
        with open(p + ".tmp", "w") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rs:
                fh.write("\t".join("" if r[c] is None else str(r[c]) for c in cols) + "\n")
        os.replace(p + ".tmp", p)
    pk = [r for r in rows_ if r["reference"] == "packaged"]
    return dict(series=len(rows_), packaged=unit_share(rows_, lambda r: r["reference"] == "packaged"),
                packaged_keys=len({r["reference_key"] for r in pk}),
                age_packaged=unit_median((r["series"], r["age_months"]) for r in pk if r["age_months"] is not None),
                age_other=unit_median((r["series"], r["age_months"]) for r in rows_
                                      if r["reference"] == "other" and r["age_months"] is not None),
                path=os.path.relpath(path, S.records_root()))


def month_of(iso):
    return int(iso[:4]) * 12 + int(iso[5:7]) - 1


# ------------------------------------------------------------------------------------------------------------ parts

def part_reach(series, universe):
    n = len(series)
    c = collections.Counter(s["reach"] for s in series)
    out = dict(census=n, universe=len(universe), counts=dict(c),
               reachable=wilson(c["alone"] + c["range"], n), alone=wilson(c["alone"], n), range=wilson(c["range"], n),
               table=wilson(c["table"], n), none=wilson(c["none"], n))
    hts = [s for s in series if "Expression profiling by high throughput sequencing" in (s.get("gdstype") or "")]
    out["reachable_hts_expression"] = wilson(sum(1 for s in hts if s["reach"] in ("alone", "range")), len(hts))
    by_year = {}
    for y in sorted({s.get("year") for s in series if s.get("year")}):
        ss = [s for s in series if s.get("year") == y]
        by_year[y] = wilson(sum(1 for s in ss if s["reach"] in ("alone", "range")), len(ss))
    out["reachable_by_year"] = by_year
    tables = [s for s in series if s["reach"] == "table"]
    out["tables_described"] = dict(series=len(tables),
                                   bytes=sum(sum((s.get("bytes_by_kind") or {}).get("table", 0) for _ in [0]) for s in tables),
                                   files=sum((s.get("files_by_kind") or {}).get("table", 0) for s in tables),
                                   by_type=dict(collections.Counter((s.get("gdstype") or "")[:60] for s in tables).most_common(8)))
    return out


def classify_statement(st):
    pats = {e["pattern"] for rel in (st.get("releases") or {}).values() for ev in rel.values() for e in ev}
    if pats & RELEASE_PATTERNS:
        return "states_release"
    if pats & REFERENCE_PATTERNS:
        return "names_reference"
    return "neither"


def reading_lists(stated, series, n=300, seed=SEED):
    """The seeded samples for readings by a person: `reading_300_all.tsv` (any census series: the second reading of the
    statement classes) and `reading_300_not_stated.tsv` (series the patterns read no release or reference from), with
    the class the patterns gave, the texts they matched and where the SOFT file's head lies in the store."""
    acc = {s["accession"] for s in series}
    sts = sorted((s for s in stated if s["accession"] in acc and s.get("stated") is not None), key=lambda s: s["accession"])
    out = {}
    for name, pool in (("all", sts), ("not_stated", [s for s in sts if classify_statement(s) == "neither"])):
        rng = random.Random(f"{seed}:{name}")
        pick = sorted(rng.sample(pool, min(n, len(pool))), key=lambda s: s["accession"])
        path = CE.rec(f"reading_300_{name}.tsv")
        with open(path + ".tmp", "w") as fh:
            fh.write("accession\tfold\tclass_by_patterns\tassemblies\ttexts\tsoft_in_store\n")
            for s in pick:
                a = s["accession"]
                texts = sorted({e["text"] for rl in (s.get("releases") or {}).values() for ev in rl.values() for e in ev})
                soft = f"raw/{a}/{a}_family.soft.gz.range-0-4194303"
                cls = classify_statement(s)
                cls = "assembly_only" if cls == "neither" and s.get("assemblies") else cls
                fh.write(f"{a}\t{FO.fold(a)}\t{cls}"
                         f"\t{';'.join(sorted(s.get('assemblies') or {}))}\t{' | '.join(texts)[:300]}\t{soft}\n")
        os.replace(path + ".tmp", path)
        out[name] = dict(pool=len(pool), listed=len(pick), path=os.path.relpath(path, S.records_root()))
    return out


def part_stated(stated, series):
    acc = {s["accession"] for s in series}
    sts = [s for s in stated if s["accession"] in acc and s.get("stated") is not None]
    c = collections.Counter(classify_statement(s) for s in sts)
    n = len(sts)
    reach = {s["accession"]: s["reach"] for s in series}
    reachable = [s for s in sts if reach.get(s["accession"]) in ("alone", "range")]
    cr = collections.Counter(classify_statement(s) for s in reachable)
    return dict(series=n, patterns_sha256=sorted({s.get("patterns") for s in sts}),
                states_release=wilson(c["states_release"], n), names_reference=wilson(c["names_reference"], n),
                neither=wilson(c["neither"], n), assembly_only=wilson(sum(1 for s in sts if classify_statement(s) ==
                                                                        "neither" and s.get("assemblies")), n),
                reachable=dict(series=len(reachable), states_release=wilson(cr["states_release"], len(reachable)),
                               names_reference=wilson(cr["names_reference"], len(reachable)),
                               neither=wilson(cr["neither"], len(reachable))),
                soft_partial=sum(1 for s in sts if s.get("soft_partial")))


def part_releases(srel, pdat):
    """The releases in use by year of deposit and organism: one release per series (`series_release`)."""
    by_year = collections.defaultdict(collections.Counter)
    for (acc, org), r in srel.items():
        if acc in pdat:
            by_year[(pdat[acc][:4], org)][series_release(r)] += 1
    out = {}
    for (y, org), c in sorted(by_year.items()):
        n = sum(c.values())
        top = c.most_common()
        cum, k80 = 0, None
        for i, (_, k) in enumerate(top, 1):
            cum += k
            if k80 is None and cum >= 0.8 * n:
                k80 = i
        out[f"{y}:{org}"] = dict(series=n, mixed=sum(1 for (a, o), r in srel.items() if o == org and a in pdat
                                                     and pdat[a][:4] == y and r["mixed"]),
                                 distinct_releases=len(c), releases_for_80pct=k80,
                                 top=[(r, k) for r, k in top[:5]], all=dict(sorted(c.items())))
    return out


def vendor_releases():
    out = collections.defaultdict(set)
    for (org, rel) in ((o, r) for rows_ in ST.VENDOR.values() for o, _a, r in rows_):
        out[org].add(rel)
    return out


def vendor_dates():
    import csv
    with open(os.path.join(HERE, "vendor_dates.tsv")) as fh:
        return {r["package"]: r["date"] for r in csv.DictReader(fh, delimiter="\t")}


def weighted_slope(points):
    """The least-squares slope of y over x of (x, y, weight) points, or None where fewer than two x differ."""
    w = sum(p[2] for p in points)
    if len({p[0] for p in points}) < 2:
        return None
    mx = sum(x * n for x, _, n in points) / w
    my = sum(y * n for _, y, n in points) / w
    return sum(n * (x - mx) * (y - my) for x, y, n in points) / sum(n * (x - mx) ** 2 for x, _, n in points)


def median_slope(pairs):
    """The slope of the median age over the year (`weighted_slope` of each year's median, weighted by its series) of
    (year, age) pairs."""
    by = collections.defaultdict(list)
    for y, a in pairs:
        by[y].append(a)
    return weighted_slope([(y, statistics.median(v), len(v)) for y, v in by.items()])


def growth_by_year(rows_, seed=SEED, b=2000):
    """How much older the median list is with every year of deposit: the least-squares slope of each year's median age
    at submission (`age_submitted`, months) over the year of deposit (the year of the first public date, as
    `to_submission_by_year`), each year weighted by its series, in months a year (`slope`), with a 95 % percentile
    interval (`lo`, `hi`) from `b` bootstrap resamples of the series, a series' ages in each of its organisms
    resampled together (`unit_bootstrap.resamples`, seed `seed`), over the ages at submission, one per series and
    organism (`series`), the distinct series among them (`units`) and the years they fall in (`years`)."""
    kept = [x for x in rows_ if x["age_submitted"] is not None]
    pairs = [(x["year"], x["age_submitted"]) for x in kept]
    by_unit = collections.defaultdict(list)
    for x, p in zip(kept, pairs):
        by_unit[x["series"]].append(p)
    groups = [by_unit[u] for u in sorted(by_unit)]
    out = dict(age="to_submission", unit="months a year", series=len(pairs), units=len(groups),
               years=len({y for y, _ in pairs}))
    slope = median_slope(pairs)
    if slope is None:
        return dict(out, slope=None, lo=None, hi=None)
    boot = [median_slope([p for i in row for p in groups[i]]) for idx in UB.resamples(len(groups), seed, b)
            for row in idx]
    boot = [s for s in boot if s is not None]
    lo, hi = UB.ends(boot)
    return dict(out, slope=round(slope, 2), lo=round(lo, 2), hi=round(hi, 2), resamples=len(boot))


def part_age(srel, series_by, stated_by, rdates, readmonths):
    """The age of each dated series' annotation on the day of deposit, by its dating's release (`series_release`),
    over every series and per half of the fold (`all_open`, `all_sealed`, `all_both`: `halves.every_half`), and how
    much older the median list is with every year of deposit (`growth_by_year`, and per half `growth_by_year_open`,
    `_sealed`, `_both`). The ages by IDTrack's dating use IDTrack as the instrument, which states no outcome of it
    (docs/fold.md, "Which half each number reads"): they are published on every half, as the ages by overlap. A row
    is a series in one organism, so a series dated in several organisms gives several rows: the medians and shares
    over rows have their intervals by the bootstrap over series (`unit_median`, `unit_share`), except per organism,
    where each series gives one row."""
    vend = vendor_releases()
    vdates = sorted((d, p) for p, d in vendor_dates().items())
    rows_ = []
    for (acc, org), r in srel.items():
        s = series_by.get(acc)
        rel = series_release(r)
        if not s or not s.get("pdat") or rel not in rdates:
            continue
        st = (stated_by.get(acc) or {}).get("dates") or {}
        age = B.age_months(rel, s["pdat"], rdates)
        sub = st.get("submitted")
        age_sub = B.age_months(rel, sub, rdates) if sub else None
        embargo = (month_of(s["pdat"]) - month_of(sub)) if sub else None
        newest = [p for d, p in vdates if d <= s["pdat"]]
        newest_pkg = newest[-1] if newest else None
        newest_rel = max((rr for o, a, rr in ST.VENDOR.get(newest_pkg, []) if o == org), default=None) if newest_pkg else None
        rows_.append(dict(series=acc, organism=org, year=int(s["pdat"][:4]), release=rel, age=age,
                          age_from_oldest=B.age_months(r["release_oldest"], s["pdat"], rdates), age_submitted=age_sub,
                          embargo_months=embargo, at_vendor_release=rel in vend.get(org, set()),
                          newest_vendor_release=newest_rel, at_newest_vendor=rel == newest_rel, mixed=r["mixed"]))
    def age(xs, what="age"):  # the median of an age over rows of series and organism (`unit_median`)
        return unit_median((x["series"], x[what]) for x in xs if x[what] is not None)
    by_half = H.every_half(rows_, lambda xs: years(age(xs)))
    out = dict(all=years(age(rows_)), mixed=sum(1 for x in rows_ if x["mixed"]),
               all_from_oldest=years(age(rows_, "age_from_oldest")),
               **{f"all_{half}": v for half, v in by_half.items()},
               to_submission=age(rows_, "age_submitted"),
               without_embargo_over_12_months=age([x for x in rows_ if x["embargo_months"] is not None
                                                   and x["embargo_months"] <= 12]),
               embargo_over_12_months=unit_share(rows_, lambda x: (x["embargo_months"] or 0) > 12))
    out["by_year"] = {y: years(age([x for x in rows_ if x["year"] == y])) for y in sorted({x["year"] for x in rows_})}
    out["to_submission_by_year"] = {y: years(age([x for x in rows_ if x["year"] == y], "age_submitted"))
                                    for y in sorted({x["year"] for x in rows_})}
    out["growth_by_year"] = growth_by_year(rows_)
    out.update({f"growth_by_year_{half}": v for half, v in H.every_half(rows_, growth_by_year).items()})
    out["by_organism"] = {o: median_ci([x["age"] for x in rows_ if x["organism"] == o])
                          for o in sorted({x["organism"] for x in rows_})}
    out["by_release"] = {r: age([x for x in rows_ if x["release"] == r]) for r in sorted({x["release"] for x in rows_})}
    out["at_vendor_release"] = dict(share=unit_share(rows_, lambda x: x["at_vendor_release"]),
                                    age=age([x for x in rows_ if x["at_vendor_release"]]),
                                    age_others=age([x for x in rows_ if not x["at_vendor_release"]]))
    hm = [x for x in rows_ if x["newest_vendor_release"] is not None]
    out["vendor_lag"] = dict(
        series=len(hm), at_newest_vendor=unit_share(hm, lambda x: x["at_newest_vendor"]),
        at_older_vendor=unit_share(hm, lambda x: x["at_vendor_release"] and not x["at_newest_vendor"]),
        not_vendor=unit_share(hm, lambda x: not x["at_vendor_release"]),
        age_at_newest=age([x for x in hm if x["at_newest_vendor"]]),
        age_at_older=age([x for x in hm if x["at_vendor_release"] and not x["at_newest_vendor"]]),
        age_not_vendor=age([x for x in hm if not x["at_vendor_release"]]))
    by_named = collections.defaultdict(list)
    for x in rows_:
        st = stated_by.get(x["series"]) or {}
        pk = sorted({e["text"] for rel in (st.get("releases") or {}).values() for ev in rel.values() for e in ev
                     if e["pattern"] in REFERENCE_PATTERNS})
        if pk:
            by_named[";".join(pk)[:60]].append(x)
    out["by_named_reference"] = {k: age(v) for k, v in sorted(by_named.items(), key=lambda kv: -len(kv[1]))[:15]}
    return out, rows_


def stated_releases_of(st, org):
    rel = (st.get("releases") or {})
    return rel.get(org) or rel.get("_unknown") or {}


def part_validation(dated, stated_by):
    """The dating against the stated releases (module docstring, Validation): `validation_summary` of
    `validation_checks`."""
    return validation_summary(validation_checks(dated, stated_by))


def validation_checks(dated, stated_by):
    """One check per dated list of a stated series and organism and per stated release (`held` None where the stated
    release is above the target release: not scored)."""
    checks = []
    for d in dated:
        st = stated_by.get(d["series"])
        if not st or not st.get("stated"):
            continue
        rel = stated_releases_of(st, d["organism"])
        if not rel:
            continue
        band = list_band(d)
        if not band:
            continue
        grch37_list = d["organism"] == "homo_sapiens" and B.newest(d.get("ids_band") or band) <= 75
        for r, ev in rel.items():
            r = int(r)
            texts = [e["text"] for e in ev]
            grch37_ref = any(GRCH37.search(t) for t in texts)
            if r > MAX_RELEASE:
                cls, held = "after_graphs", None
            else:
                cls = "grch37" if (grch37_list or grch37_ref) else "grch38"
                held = B.holds(band, r) or (grch37_ref and B.holds(band, 75))
            by_kind = {}
            for kind in ("ids", "symbols"):
                kb = d.get(f"{kind}_band") or []
                if kb:
                    by_kind[kind] = dict(held=(B.holds(kb, r) or (grch37_ref and B.holds(kb, 75))) if r <= MAX_RELEASE
                                         else None,
                                         width=len(kb))
            counts = {}
            for kind in ("ids", "symbols"):
                c = d.get(f"{kind}_counts") or {}
                if c:
                    counts[kind] = dict(at_stated=c.get(str(r)), at_newest=c.get(str(B.newest(d.get(f"{kind}_band")))),
                                        n=d.get(f"{kind}_n"))
            pats = [e["pattern"] for e in ev]
            vend = [e["text"] for e in ev if e["pattern"] in REFERENCE_PATTERNS]
            reference = (f"vendor:{vend[0].lower()}" if vend else f"release:{r}")
            checks.append(dict(list=d["list"], series=d["series"], organism=d["organism"], stated=r, cls=cls,
                               fold=FO.fold(d["series"]), reference=reference, patterns=sorted(set(pats)),
                               by_kind=by_kind,
                               length=length_bin(d.get("ids_n") or d.get("symbols_n") or 0),
                               held=held, band_lo=band[0], band_hi=band[-1], band_n=len(band),
                               texts=texts[:3], fields=sorted({e["field"] for e in ev})[:3], counts=counts))
    return checks


def held_within(c):
    """The check's band holds the stated release and is at most `WITHIN` releases wide."""
    return bool(c["held"]) and c["band_n"] <= WITHIN


def validation_summary(checks):
    """The checks counted: lists held, series all held or contradicted, by class, reference, kind and length, and
    the disagreements. Beside each share of the lists held (`lists_held`; `held` per reference; `by_length`) stands
    the share of the lists whose band holds the stated release and is at most `WITHIN` releases wide
    (`lists_held_within`; `held_within` per reference; `by_length_within`): how narrow the band that held was. Every
    share and median here is over checks, of which a series gives several (its lists, its stated releases): its
    interval is the bootstrap over series (`unit_share`, `unit_median`: a series' checks are resampled together), with
    the series counted beside it; `series_all_held` and `series_any_contradicted` are over a series' stated releases
    (one row per series and stated release), the same."""
    scored = [c for c in checks if c["held"] is not None]
    by_series = collections.defaultdict(list)
    for c in scored:
        by_series[(c["series"], c["stated"])].append(c["held"])
    statements = [(key[0], all(v)) for key, v in by_series.items()]
    out = dict(checks=len(checks), scored=len(scored), after_graphs=sum(1 for c in checks if c["held"] is None),
               lists_held=unit_share(scored, lambda c: c["held"]),
               lists_held_within=unit_share(scored, held_within),
               series_statements=len(by_series),
               series_all_held=unit_share(statements, lambda s: s[1], unit=lambda s: s[0]),
               series_any_contradicted=unit_share(statements, lambda s: not s[1], unit=lambda s: s[0]),
               width=unit_median((c["series"], c["band_n"]) for c in scored))
    for cls in ("grch38", "grch37"):
        cs = [c for c in scored if c["cls"] == cls]
        out[cls] = dict(lists_held=unit_share(cs, lambda c: c["held"]), lists_held_within=unit_share(cs, held_within),
                        width=unit_median((c["series"], c["band_n"]) for c in cs),
                        series=len({c["series"] for c in cs}))
    seen, dis = set(), []
    for c in scored:
        if not c["held"] and (c["series"], c["stated"], c["band_lo"], c["band_hi"]) not in seen:
            seen.add((c["series"], c["stated"], c["band_lo"], c["band_hi"]))
            dis.append(c)
    out["disagreements"] = dis
    refs = collections.defaultdict(list)
    for c in scored:
        refs[c["reference"]].append(c)
    out["by_reference"] = {k: dict(lists=len(v), series=len({c["series"] for c in v}),
                                   held=unit_share(v, lambda c: c["held"]), held_within=unit_share(v, held_within),
                                   widths=dict(sorted(collections.Counter(c["band_n"] for c in v).items())))
                           for k, v in sorted(refs.items(), key=lambda kv: -len(kv[1]))}
    vend = [c for c in scored if c["reference"].startswith("vendor:")]
    other = [c for c in scored if not c["reference"].startswith("vendor:")]
    out["vendor_references"] = dict(references=len({c["reference"] for c in vend}),
                                    lists_held=unit_share(vend, lambda c: c["held"]),
                                    lists_held_within=unit_share(vend, held_within))
    out["other_references"] = dict(references=len({c["reference"] for c in other}),
                                   lists_held=unit_share(other, lambda c: c["held"]),
                                   lists_held_within=unit_share(other, held_within))
    out["widths"] = dict(sorted(collections.Counter(c["band_n"] for c in scored).items()))
    for kind in ("ids", "symbols"):
        cs = [c for c in scored if kind in c["by_kind"] and c["by_kind"][kind]["held"] is not None]
        ks = [c["by_kind"][kind] for c in cs]
        out[f"by_kind_{kind}"] = dict(lists_held=unit_share(cs, lambda c: c["by_kind"][kind]["held"]),
                                      lists_held_within=unit_share(cs, lambda c: c["by_kind"][kind]["held"]
                                                                   and c["by_kind"][kind]["width"] <= WITHIN),
                                      widths=dict(sorted(collections.Counter(k["width"] for k in ks).items())))
    lengths = sorted({c["length"] for c in scored})
    out["by_length"] = {b: unit_share([c for c in scored if c["length"] == b], lambda c: c["held"]) for b in lengths}
    out["by_length_within"] = {b: unit_share([c for c in scored if c["length"] == b], held_within) for b in lengths}
    return out


def part_mixtures(srel, series_by):
    every = {acc for acc, s in series_by.items() if s.get("every_sample")}
    res = {}
    for name, keep in (("every_sample", lambda acc: acc in every), ("all", lambda acc: True)):
        xs = [(k, r) for k, r in srel.items() if keep(k[0]) and r["lists"] >= 2]
        res[name] = dict(series=len(xs), mixed=unit_share(xs, lambda x: x[1]["mixed"], unit=lambda x: x[0][0]),
                         mixed_series=[dict(series=k[0], organism=k[1], bands=r["bands"], spread=r["spread"],
                                            lists=r["lists"])
                                       for k, r in xs if r["mixed"]][:200])
    return res


def mixtures_listed(mix):
    """(published, sealed) of the mixtures by IDTrack's dating: the counts stay published; of the mixed series listed
    with their bands, a series held out lies in the sealed file (`halves.listed`)."""
    published, sealed = {}, {}
    for name, m in mix.items():
        shown, apart = H.listed(m["mixed_series"])
        published[name], sealed[name] = dict(m, mixed_series=shown), dict(mixed_series=apart)
    return published, sealed


def idset_key(d):
    doc = content(d["content"])
    vals = doc.get("ids") or doc.get("symbols") or []
    return hashlib.sha256("\n".join(sorted(vals)).encode()).hexdigest()[:20]


def part_coverage(dated, srel, stated_by):
    key_series = collections.defaultdict(set)
    key_info = {}
    key_of = collections.defaultdict(list)
    for d in dated:
        band = list_band(d)
        if not band:
            continue
        k = idset_key(d)
        key_series[k].add(d["series"])
        if k not in key_of[(d["series"], d["organism"])]:
            key_of[(d["series"], d["organism"])].append(k)
        info = key_info.setdefault(k, dict(organism=d["organism"], band=list(B.ends(band)),
                                           n=d.get("ids_n") or d.get("symbols_n"),
                                           texts=collections.Counter()))
        st = stated_by.get(d["series"]) or {}
        for rel in (st.get("releases") or {}).values():
            for ev in rel.values():
                for e in ev[:1]:
                    info["texts"][e["text"]] += 1
    all_series = set().union(*key_series.values()) if key_series else set()
    covered, steps = set(), []
    remaining = dict(key_series)
    while remaining and len(covered) < len(all_series):
        k = max(remaining, key=lambda k: (len(remaining[k] - covered), k))
        gain = remaining.pop(k) - covered
        if not gain:
            break
        covered |= gain
        steps.append((k, len(gain), len(covered)))
    n = len(all_series)

    def keys_for(share):
        for i, (_, _, c) in enumerate(steps, 1):
            if c >= share * n:
                return i
        return None
    top = []
    for k, g, c in steps[:25]:
        i = key_info[k]
        top.append(dict(key=k, organism=i["organism"], band=i["band"], genes=i["n"], series=len(key_series[k]),
                        new_series=g, cumulative_share=round(c / n, 4), statements=i["texts"].most_common(3)))
    return dict(dated_series=n, distinct_lists=len(key_series), keys_for_50pct=keys_for(0.5), keys_for_80pct=keys_for(0.8),
                keys_for_90pct=keys_for(0.9), top=top,
                shared_lists=sum(1 for v in key_series.values() if len(v) >= PA.SHARED)), key_series, key_of


# ------------------------------------------------------------------------------------------------------------ (a), (3)

class Codes:
    """The conversion tables of one organism, each read once: per release an array of answer codes aligned with the
    organism's strings (`conversions.plan`), the answers interned across releases, so that every comparison of two
    releases on a list is a comparison of two arrays. A table that lacks a string of the plan is refused (it was made
    from another plan): a string is never read as answered by nothing."""

    def __init__(self, label, organism, log=print):
        import numpy as np
        from idtrack_reproducibility.experiments.survey import conversions as CV
        f = CV.folder(label, organism)
        with open(os.path.join(f, "plan.json")) as fh:
            pl = json.load(fh)
        with gzip.open(os.path.join(f, "strings.json.gz"), "rt") as fh:
            self.strings = json.load(fh)
        self.index = {v: k for k, v in enumerate(self.strings)}
        self.answers, codes, self.cols = [], {}, {}
        for r in pl["releases"]:
            t = CV.load_table(label, organism, r)
            if t is None:
                continue
            lacking = sum(1 for v in self.strings if v not in t)
            if lacking:
                raise ValueError(f"{organism}: the conversion table of release {r} lacks {lacking} of the plan's "
                                 f"{len(self.strings)} strings: made from another plan (conversions.py)")
            col = np.empty(len(self.strings), dtype=np.int32)
            for k, v in enumerate(self.strings):
                a = t[v]
                c = codes.get(a)
                if c is None:
                    c = codes[a] = len(self.answers)
                    self.answers.append(a)
                col[k] = c
            self.cols[r if r == "none" else int(r)] = col
            del t
        log(f"{organism}: {len(self.cols)} releases of {len(self.strings)} strings read once")

    def __contains__(self, r):
        return r in self.cols

    def idx(self, values):
        import numpy as np
        return np.array([self.index[v] for v in values if v in self.index], dtype=np.int64)

    def col(self, r):
        return self.cols[r]

    def answer(self, r, i):
        return self.answers[self.cols[r][i]]


_CODES = {}


def tables(label, organism):
    """The organism's `Codes` (read once per process), or None without a plan."""
    from idtrack_reproducibility.experiments.survey import conversions as CV
    if not os.path.exists(os.path.join(CV.folder(label, organism), "plan.json")):
        return None
    key = (label, organism)
    if key not in _CODES:
        _CODES.clear()  # one organism's codes at a time
        _CODES[key] = Codes(label, organism)
    return _CODES[key]


def length_bin(n):
    for lo, hi in ((0, 999), (1000, 9999), (10000, 24999), (25000, 39999), (40000, 10 ** 9)):
        if lo <= n <= hi:
            return f"{lo}-{hi if hi < 10 ** 9 else 'more'}"


def contents_by_organism(cells_):
    """{organism: {content: the first dated list of it}} over every cell: each content is read once for all cells."""
    by_org = collections.defaultdict(dict)
    for _, _, dated, _ in cells_:
        for d in dated:
            by_org[d["organism"]].setdefault(d["content"], d)
    return by_org


def distinct(dated):
    """The (organism, content) of each distinct list among `dated`, in order."""
    return list(dict.fromkeys((d["organism"], d["content"]) for d in dated))


def part_band_cost(cells_, label):
    """What the band costs, for each cell of the fold (`halves.cells`: the lists IDTrack dated, by half): per distinct
    list and kind, the share of its identifiers whose answer at the target release differs between the releases of its
    band. Each content is computed once, organism by organism (one organism's tables in memory at a time), and every
    cell is summarised from those rows."""
    import numpy as np
    costs = {}  # (organism, content): its rows, one per kind
    for org, ds in contents_by_organism(cells_).items():
        tab = tables(label, org)
        if not tab:
            continue
        for sha, d in sorted(ds.items(), key=lambda kv: (B.newest(list_band(kv[1])) or 0, kv[0])):
            doc = content(sha)
            rows_ = costs.setdefault((org, sha), [])
            for kind in ("ids", "symbols"):
                band = [r for r in d.get(f"{kind}_band") or [] if r in tab]
                vals = doc.get(kind) or []
                if not vals or not d.get(f"{kind}_band"):
                    continue
                if len(d[f"{kind}_band"]) == 1:
                    rows_.append(dict(organism=org, kind=kind, width=1, n=len(vals), share=0.0))
                    continue
                if len(band) < len(d[f"{kind}_band"]):
                    continue
                ix = tab.idx(vals)
                if not len(ix):
                    continue
                first = tab.col(band[0])[ix]
                differs = np.zeros(len(ix), dtype=bool)
                for r in band[1:]:
                    differs |= tab.col(r)[ix] != first
                rows_.append(dict(organism=org, kind=kind, width=len(band), n=len(ix), share=float(differs.mean())))
        print(f"band_cost: {org} done", flush=True)
    def cell(dated):
        first = first_series(dated)
        return band_cost_summary([dict(r, series=first[key]) for key in distinct(dated) for r in costs.get(key, ())])
    return [cell(dated) for _, _, dated, _ in cells_]


def first_series(dated):
    """{(organism, content): the series of the first of `dated` that holds it}: the unit a distinct list's row is
    resampled with where a part counts each distinct content once (module docstring, Intervals)."""
    out = {}
    for d in dated:
        out.setdefault((d["organism"], d["content"]), d["series"])
    return out


def band_cost_summary(rows_):
    """Per kind, the distinct lists' shares of identifiers whose answer differs within the band: their median, per
    width and per length, and the share of lists where none differs; a series gives several lists, so each interval is
    the bootstrap over series (`unit_median`, `unit_share`; a content goes with its first series, `first_series`)."""
    out = {}
    for kind in ("ids", "symbols"):
        rs = [r for r in rows_ if r["kind"] == kind]
        out[kind] = dict(lists=len(rs), zero=unit_share(rs, lambda r: r["share"] == 0),
                         share=unit_median((r["series"], r["share"]) for r in rs),
                         by_width={w: unit_median((r["series"], r["share"]) for r in rs if r["width"] == w)
                                   for w in sorted({r["width"] for r in rs})},
                         by_length={b: unit_median((r["series"], r["share"]) for r in rs if length_bin(r["n"]) == b)
                                    for b in sorted({length_bin(r["n"]) for r in rs})},
                         max=max((r["share"] for r in rs), default=None))
    return out


def learning_half(acc):
    """0 for a series the reading by year learns from, 1 for one it is judged on (a seeded split of the series, apart
    from the fold)."""
    return int(hashlib.sha256(f"{SEED}:{acc}".encode()).hexdigest()[:8], 16) % 2


def part_year_reading(cells_, pdat, label):
    """For each cell of the fold (`halves.cells`), learned on half the cell's series (the releases in use per organism
    and year, `series_release` of IDTrack's dating, `learning_half`), judged on the other: a list's identifiers read at
    its year's commonest release (and at the year's releases by their shares, and without a release) against the
    conversion of the list at its own band's newest release (the conversion tables are of one release each);
    `mode_in_band`: the year's commonest release lies in the list's band. Each content is read once, organism by
    organism, and each agreement of two releases on it computed once for every cell."""
    dists = []
    for _, _, dated, _ in cells_:
        dist = collections.defaultdict(collections.Counter)
        for (acc, org), r in series_releases(dated).items():
            if acc in pdat and learning_half(acc) == 0:
                dist[(org, pdat[acc][:4])][series_release(r)] += 1
        dists.append(dist)
    uses = collections.defaultdict(lambda: collections.defaultdict(list))  # organism: content: [(cell, list)]
    for k, (_, _, dated, _) in enumerate(cells_):
        for d in dated:
            if d["series"] in pdat and learning_half(d["series"]) == 1:
                uses[d["organism"]][d["content"]].append((k, d))
    out = [collections.defaultdict(list) for _ in cells_]
    for org, by_content in uses.items():
        tab = tables(label, org)
        if not tab or "none" not in tab:
            continue
        for sha, xs in sorted(by_content.items(), key=lambda kv: (B.newest(list_band(kv[1][0][1])) or 0, kv[0])):
            memo, ixs, agreed = {}, {}, {}  # (cell, year, newest): result; kind: its indices; (kind, newest, r)

            def agree(kind, newest, r):
                if r not in tab:
                    return None
                if (kind, newest, r) not in agreed:
                    ix = ixs[kind]
                    agreed[(kind, newest, r)] = float((tab.col(r)[ix] == tab.col(newest)[ix]).mean())
                return agreed[(kind, newest, r)]
            for k, d in xs:
                y = pdat[d["series"]][:4]
                dst = dists[k].get((org, y))
                band = list_band(d)
                newest = B.newest(band)
                if not dst or newest not in tab:
                    continue
                key = (k, y, newest)
                if key not in memo:
                    if not ixs:
                        doc = content(sha)
                        ixs.update({kind: tab.idx(doc.get(kind) or []) for kind in ("ids", "symbols")})
                    mode = max(dst.items(), key=lambda rc: (rc[1], -rc[0]))[0]
                    res = {}
                    for kind in ("ids", "symbols"):
                        if not len(ixs[kind]):
                            continue
                        tot = sum(c for r, c in dst.items() if r in tab)
                        expected = sum(c * agree(kind, newest, r) for r, c in dst.items() if r in tab) / tot if tot \
                            else None
                        res[kind] = dict(year_mode=agree(kind, newest, mode), year_expected=expected,
                                         today=agree(kind, newest, "none"), mode_in_band=B.holds(band, mode))
                    memo[key] = res
                for kind, r_ in memo[key].items():
                    out[k][kind].append(dict(r_, series=d["series"]))
        print(f"year_reading: {org} done", flush=True)
    return [year_reading_summary(o) for o in out]


def year_reading_summary(out):
    """Per kind, the lists' agreements (`part_year_reading`): their medians and the share of lists whose band holds
    the year's commonest release; a series gives several lists, so each interval is the bootstrap over series
    (`unit_median`, `unit_share`)."""
    def median(rs, what):
        return unit_median((r["series"], r[what]) for r in rs if r[what] is not None)
    res = {}
    for kind, rs in out.items():
        res[kind] = dict(lists=len(rs), year_mode=median(rs, "year_mode"), year_expected=median(rs, "year_expected"),
                         today=median(rs, "today"),
                         mean_year_mode=round(statistics.fmean([r["year_mode"] for r in rs if r["year_mode"] is not None] or [0]), 5),
                         mean_today=round(statistics.fmean([r["today"] for r in rs if r["today"] is not None] or [0]), 5),
                         mode_in_band=unit_share(rs, lambda r: r["mode_in_band"]))
    return res


# ------------------------------------------------------------------------------------------------------------ (b)

def part_pairs(dated, key_series):
    lists = []
    seen = set()
    for d in dated:
        if d["content"] in seen or not d.get("ids_band"):
            continue
        doc = content(d["content"])
        if not doc.get("pairs"):
            continue
        seen.add(d["content"])
        k = idset_key(d)
        series = {x["series"] for x in dated if x["content"] == d["content"]}
        lists.append(dict(key=d["content"], organism=d["organism"], series=series, band=B.ends(d["ids_band"]),
                          shared=len(key_series.get(k, ())) >= PA.SHARED))
    sample = PA.sample_pairs(lists)
    agg = collections.defaultdict(collections.Counter)
    npairs = collections.Counter()
    examples = collections.defaultdict(list)
    per_pair = []
    for stratum, a, b in sample:
        c, ex = PA.compare(content(a["key"])["pairs"], content(b["key"])["pairs"])
        agg[stratum].update(c)
        npairs[stratum] += 1
        sa, sb = sorted(a["series"]), sorted(b["series"])
        per_pair.append(dict(stratum=stratum, a=a["key"], b=b["key"], a_band=list(a["band"]), b_band=list(b["band"]),
                             distance=B.distance(a["band"], b["band"]),
                             a_series=sa[:5], b_series=sb[:5],
                             fold=FO.of_units(sa + sb), counts=c))
        for k, v in ex.items():
            if len(examples[k]) < 10:
                examples[k].extend(v[:2])
    out = {}
    for st in sorted(agg):
        c = agg[st]
        n = npairs[st]
        rows_named, rows_ph = c["rows_named"], c["rows_placeholder"]
        out[st] = dict(pairs=n, rows_named=rows_named, rows_placeholder=rows_ph,
                       mean_per_pair={k: round(v / n, 1) for k, v in sorted(c.items())},
                       share_of_rows={k: round(v / (rows_named if k.endswith("_named") else rows_ph), 5)
                                      for k, v in sorted(c.items()) if k.startswith("by_") and (rows_named if k.endswith("_named") else rows_ph)})
    path = CE.rec("pairs_compared.jsonl")
    with open(path + ".tmp", "w") as fh:
        for r in per_pair:
            fh.write(json.dumps(r, sort_keys=True) + "\n")
    os.replace(path + ".tmp", path)
    for st in out:
        ps = [r["counts"] for r in per_pair if r["stratum"] == st]
        for what, keys in (("wrong_by_symbol_named", ("by_symbol_wrong_swap_named", "by_symbol_wrong_other_named")),
                           ("lost_by_id_named", ("by_id_lost_named",)),
                           ("swaps_named", ("symbol_two_ids_swap_named",))):
            v = [sum(c.get(k, 0) for k in keys) for c in ps]
            out[st][f"pairs_with_{what}"] = {f">={t}": wilson(sum(1 for x in v if x >= t), len(v)) for t in (1, 10, 100)}
    return dict(lists=len(lists), shared_lists=sum(1 for x in lists if x["shared"]), strata=out,
                examples={k: v[:10] for k, v in examples.items()}, placeholder_rule=PA.PLACEHOLDER.pattern)


# ------------------------------------------------------------------------------------------------------------ flags

DATE_NAME = re.compile(r"^(?:\d{1,2}-(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)|"
                       r"(?:Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)-\d{1,2}|\d{4}-\d{2}-\d{2})$", re.I)
UNIQUE_SUFFIX = re.compile(r"^(.+)[.-](\d{1,2})$")
RECENT = ("2024", "2025", "2026")  # the years of deposit the checks before deposit are counted on


def part_flags(cells_, pdat, label):
    """The checks before deposit on the series of 2024 to 2026 (docs: each flag, when it fires and how it is judged by
    the list's own two columns), for each cell of the fold (`halves.cells`: the lists IDTrack dated, by half). What a
    flag finds in one list's content or in one series is the same in every cell that holds it: each content is read
    once, organism by organism (one organism's tables in memory at a time), and every cell is counted from those
    findings."""
    recent = {acc for acc, p in pdat.items() if p[:4] in RECENT}
    firsts = [first_lists(dated, recent) for _, _, dated, _ in cells_]
    by_org = collections.defaultdict(lambda: collections.defaultdict(set))  # organism: content: its releases read
    for lists_ in firsts:
        for sha, d in lists_.items():
            by_org[d["organism"]][sha].add(B.newest(d.get("ids_band")))
    names, rows_ = {}, {}  # content: the name flags' counts; (organism, content, release): (rows fired, right)
    for org, xs in by_org.items():
        tab = tables(label, org)
        for sha, ats in xs.items():
            doc = content(sha)
            names[sha] = name_flags(doc)
            for at in ats:
                if tab and at in tab:
                    rows_[(org, sha, at)] = id_symbol_flags(doc, tab, at)
    print("flags: done", flush=True)
    mixed_right = {}  # (series, organism): whether a fired series is right
    return [flags_summary(dated, lists_, recent, names, rows_, mixed_right)
            for (_, _, dated, _), lists_ in zip(cells_, firsts)]


def first_lists(dated, recent):
    """{content: its first list} among the lists of the recent series."""
    lists_ = {}
    for d in dated:
        if d["series"] in recent:
            lists_.setdefault(d["content"], d)
    return lists_


def name_flags(doc):
    """(rows fired, right) of the date-shaped names and of the names made unique, in one list's content."""
    pairs = doc.get("pairs") or []
    syms = [s for _, s in pairs] if pairs else (doc.get("symbols") or [])
    ids_of = collections.defaultdict(set)
    for i, s in pairs:
        ids_of[s].add(i)
    f1 = [s for s in syms if DATE_NAME.match(s)]
    date_r = sum(1 for s in f1 if ids_of.get(s))  # the row has an Ensembl id: a gene's name made a date
    symset = set(syms)
    f2 = [s for s in syms if UNIQUE_SUFFIX.match(s) and UNIQUE_SUFFIX.match(s).group(1) in symset]
    uniq_r = sum(1 for s in f2 if ids_of.get(s) and ids_of.get(UNIQUE_SUFFIX.match(s).group(1))
                 and ids_of[s] != ids_of[UNIQUE_SUFFIX.match(s).group(1)])
    return (len(f1), date_r), (len(f2), uniq_r)


def id_symbol_flags(doc, tab, at):
    """(rows fired, right) of an id and a symbol of one row naming different genes at the release `at` (by the
    conversion tables: a table is of one release); right when the list itself holds the symbol's gene on another
    row."""
    ids_in = set(doc.get("ids") or [])
    f = right = 0
    for i, s in doc.get("pairs") or []:
        ai = tab.answer(at, tab.index[i]) if i in tab.index else None
        as_ = tab.answer(at, tab.index[s]) if s in tab.index else None
        if not ai or not as_ or ai.split("#")[0] == "" or as_.split("#")[0] == "":
            continue
        gi, gs = set(ai.split("#")[0].split("|")), set(as_.split("#")[0].split("|"))
        if not gi & gs:
            f += 1
            others = {x.split(".")[0] for x in gs}
            right += int(bool(others & {x for x in ids_in if x != i}))
    return f, right


def flags_summary(dated, lists_, recent, names, rows_, mixed_right):
    """The flags of one cell: `dated` its lists, `lists_` the first list of each content of its recent series, with
    the findings of each content (`names`, `rows_`) and of each fired series (`mixed_right`, filled as it is read).
    Every share is over rows of which a series gives several (a series in each of its organisms, its lists, a list's
    rows): its interval is the bootstrap over series (`unit_share`, `unit_ratio`)."""
    out = {}
    # mixed releases in a series: right when two of its lists give one id two symbols, or their id sets differ
    srel = series_releases(dated)
    mixed = [(k, r) for k, r in srel.items() if k[0] in recent and r["lists"] >= 2]
    fired = [(k, r) for k, r in mixed if r["mixed"]]
    of_series = collections.defaultdict(list)
    for d in dated:
        of_series[(d["series"], d["organism"])].append(d)
    right = 0
    for key, r in fired:
        if key not in mixed_right:
            docs = [content(d["content"]) for d in of_series[key]]
            maps_ = [dict((i, s) for i, s in doc.get("pairs") or []) for doc in docs]
            idsets = [set(doc.get("ids") or doc.get("symbols") or []) for doc in docs]
            renamed = any(m1[i] != m2[i] for m1, m2 in zip(maps_, maps_[1:]) for i in set(m1) & set(m2))
            mixed_right[key] = renamed or any(a != b for a, b in zip(idsets, idsets[1:]))
        right += int(mixed_right[key])
    unit = lambda x: x[0][0]  # noqa: E731  (a row of series and organism: its series)
    out["mixed_releases"] = dict(series=len(mixed), fired=unit_share(mixed, lambda x: x[1]["mixed"], unit=unit),
                                 right=unit_share(fired, lambda x: mixed_right[x[0]], unit=unit))
    # row-level flags, per distinct list of the recent series (a list goes with its series: the first list of its
    # content); a series gives several lists, and a list several rows
    n_lists = len(lists_)
    found = [(d["series"], names[sha]) for sha, d in lists_.items()]
    for name, k in (("date_shaped_names", 0), ("names_made_unique", 1)):
        fired_rows = sum(x[k][0] for _, x in found)
        out[name] = dict(lists=n_lists, lists_fired=unit_share(found, lambda f: f[1][k][0], unit=lambda f: f[0]),
                         rows_fired=fired_rows, rows_right=unit_ratio([(s, x[k][1], x[k][0]) for s, x in found]))
    # an id and a symbol of one row naming different genes at the list's release (the newest of its ids' band)
    each = [(d["series"], rows_.get((d["organism"], sha, B.newest(d.get("ids_band"))))) for sha, d in lists_.items()]
    rows_found = [(s, x) for s, x in each if x is not None]
    fired_rows = sum(f for _, (f, _) in rows_found)
    out["row_id_symbol_disagree"] = dict(
        lists=n_lists, lists_fired=unit_share(each, lambda e: e[1] is not None and e[1][0], unit=lambda e: e[0]),
        rows_fired=fired_rows, rows_right=unit_ratio([(s, r, f) for s, (f, r) in rows_found]))
    return out


# ------------------------------------------------------------------------------------------------------------ main

def export_pairs(dated):
    """The two-column truth: per organism, one row per (content, id, symbol) of every distinct dated list
    (`records/census/pairs_<organism>.parquet`)."""
    import pyarrow as pa
    import pyarrow.parquet as pq
    by = collections.defaultdict(lambda: ([], [], []))
    seen = set()
    for d in dated:
        if d["content"] in seen:
            continue
        seen.add(d["content"])
        for i, s in content(d["content"]).get("pairs") or []:
            c, a, b = by[d["organism"]]
            c.append(d["content"])
            a.append(i)
            b.append(s)
    out = {}
    for org, (c, a, b) in by.items():
        path = CE.rec(f"pairs_{org}.parquet")
        pq.write_table(pa.table({"content": c, "id": a, "symbol": b}), path + ".tmp")
        os.replace(path + ".tmp", path)
        out[org] = dict(rows=len(c), lists=len(set(c)))
    return out


IDTRACK = "idtrack"
"""IDTrack's route among the guessers compared."""
ROUTES = ("genevintage", "cbgenes_ids", "cbgenes_symbols", "overlap", IDTRACK)
"""The routes compared on the census's whole lists: the two published guessers (cbGenes on the ids and, apart, on the
symbols), the dating by overlap and IDTrack's."""
ROUTE_SOURCES = {"genevintage": ("genevintage",), "cbgenes_ids": ("cbgenes",), "cbgenes_symbols": ("cbgenes",),
                 "overlap": ("ensembl",)}
"""The sources each route reads (`experiments/composed.py`; IDTrack's route is IDTrack's by name): each guesser its own
tables, the overlap Ensembl's tables of every release. No route here is composed, so the rows held out are IDTrack's."""


def supports(route, organism):
    """Whether a route answers lists of the organism: cbGenes human and mouse alone (`guessers.CB_ORG`); genevintage
    (whose fingerprints cover every species of Ensembl), the dating by overlap and IDTrack's each of the census's
    organisms."""
    return organism in GU.CB_ORG if route.startswith("cbgenes_") else True


def answer_size(answer):
    """The number of releases in an answer's set: a guesser's tie (genevintage's tied rows, its answer among them, as
    distinct Ensembl releases; cbGenes' one release), a band's span from its oldest to its newest release."""
    one, of = answer
    return len(of) if one is not None else of[1] - of[0] + 1


def held_by(answer, stated):
    """(in_set, exact) of an answer (one release or None, the answer's set) against the stated releases: a stated
    release lies in the answer's set (a guesser's tie, a band's span); a guesser's one release is a stated release."""
    one, of = answer
    in_set = any((r in of) if one is not None else B.holds(of, r) for r in stated)
    return in_set, one is not None and any(one == r for r in stated)


def part_guessers(ov, idt, stated_by):
    """The two published guessers beside the dating by overlap and IDTrack's, every route run on the same whole lists.
    A guesser's answer is one release (genevintage with its tie); the overlap's and IDTrack's answer is a band. Each
    answer against a stated release: `stated_exact` (a guesser's one release is the stated release; a band states no
    one release), `stated_in_answer_set` (the stated release is in the answer's set: genevintage's tie, a band's span);
    and its agreement with the overlap's band (`in_overlap_band`: a guesser's release lies in it, a band meets it).

    Each figure names its denominator (`n` of a rate, and `denominator` in words):
    - `guessers`, `guessers_by_half` (and IDTrack's `idtrack_open`): each route over the lists it answered (`lists`;
      against the stated releases, the stated lists it answered). A route that answers fewer lists (cbGenes: human and
      mouse alone, and none where it fails or runs out of time) is scored on lists of its own, so two routes' rates of
      this block are not compared with each other (`guessers_summary`).
    - `guessers_common_by_half` (and IDTrack's `guessers_common_idtrack_open`), per organism: `common`, each pair of
      routes that support the organism, and every such route together (`all`), on the stated lists that each of them
      answered, one denominator for the routes compared; and `every_stated`, each route that supports the organism
      over every stated list of the organism, a list it did not answer counted as not held (`guessers_common`).

    Returns (published, sealed): published, the blocks of the routes without IDTrack over every whole list
    (`guessers`) and on every half of the fold (`halves.every_half`: `guessers_by_half`, `guessers_common_by_half`),
    and IDTrack's route with them on the open half of the published file (`halves.cells`: `guessers.idtrack_open`,
    IDTrack's route in `guessers_by_half.open`, `guessers_common_idtrack_open`); sealed, every route on the sealed half
    and both and on the held-out open half of an organism on which nothing was developed (`guessers_by_half`,
    `guessers_common_by_half`). Each list's answers are in `guessers_compared.jsonl`, IDTrack's answer on a list whose
    half is held out (`fold.held_out`) only in its sealed twin `guessers_compared_sealed.jsonl`."""
    g = {(r["content"], r["organism"]): r for r in rows("guessers.jsonl")}
    idt_by = {d["list"]: d for d in idt}
    rows_ = []
    for d in ov:
        gr = g.get((d["content"], d["organism"]))
        band = list_band(d)
        answers = {}  # name: (one release or None, the answer's set: a tie's releases or a band's (oldest, newest))
        if gr:
            gv = gr.get("genevintage") or {}
            if gv.get("ensembl") is not None:
                answers["genevintage"] = (gv["ensembl"], set(gv.get("tie_ensembl") or []))
            for kind in ("ids", "symbols"):
                cb = gr.get(f"cbgenes_{kind}") or {}
                if cb.get("ensembl"):
                    answers[f"cbgenes_{kind}"] = (cb["ensembl"], {cb["ensembl"]})
        if band:
            answers["overlap"] = (None, B.ends(band))
        i = idt_by.get(d["list"])
        if i and list_band(i):
            answers[IDTRACK] = (None, B.ends(list_band(i)))
        st = stated_by.get(d["series"]) or {}
        rel = stated_releases_of(st, d["organism"]) if st.get("stated") else {}
        rows_.append(dict(list=d["list"], series=d["series"], organism=d["organism"], fold=FO.fold(d["series"]),
                          band=band, stated=[int(r) for r in rel if int(r) <= MAX_RELEASE], answers=answers))
    others = lambda name: name != IDTRACK  # noqa: E731
    published = dict(guessers=guessers_summary(rows_, others))
    open_, sealed = H.summarise(rows_, guessers_summary)
    if IDTRACK in open_["open"]:
        published["guessers"]["idtrack_open"] = open_["open"][IDTRACK]
    published["guessers_by_half"] = H.every_half(rows_, lambda rs: guessers_summary(rs, others))
    published["guessers_by_half"]["open"].update({k: v for k, v in open_["open"].items() if k == IDTRACK})
    published["guessers_common_by_half"] = H.every_half(rows_, lambda rs: guessers_common(rs, others))
    common_open, common_sealed = H.summarise(rows_, guessers_common)
    published["guessers_common_idtrack_open"] = common_open["open"]
    path = CE.rec("guessers_compared.jsonl")
    held = [r for r in rows_ if IDTRACK in r["answers"] and FO.held_out(r["fold"], r["organism"])]
    shown = [dict(r, answers={k: v for k, v in r["answers"].items() if k != IDTRACK})
             if IDTRACK in r["answers"] and FO.held_out(r["fold"], r["organism"]) else r for r in rows_]
    for p, rs in ((path, shown), (SP.sealed_name(path), held)):
        with open(p + ".tmp", "w") as fh:
            for r in rs:
                fh.write(json.dumps(dict({k: v for k, v in r.items() if k != "band"},
                                         answers={k: one if one is not None else list(of)
                                                  for k, (one, of) in r["answers"].items()}), sort_keys=True) + "\n")
        os.replace(p + ".tmp", p)
    return published, dict(guessers_by_half=sealed, guessers_common_by_half=common_sealed)


def guessers_summary(rows_, route=lambda name: True):
    """Each route's answers on `rows_` (the routes `route` keeps), over the lists it answered: the lists it answered
    and the series among them, its agreement with the overlap's band (over those lists), and against the stated
    releases (over the stated lists among them) (`part_guessers`). A series gives several lists, so each share's
    interval is the bootstrap over series (`unit_share`)."""
    res = collections.defaultdict(list)  # name: one row per list it answered
    for row in rows_:
        band, stated = row["band"], row["stated"]
        for name, (one, of) in row["answers"].items():
            if not route(name):
                continue
            in_set, exact = held_by((one, of), stated) if stated else (False, False)
            res[name].append(dict(series=row["series"], stated=bool(stated), exact=exact, in_set=in_set,
                                  in_band=B.holds(band, one) if one is not None else B.meet(band, of),
                                  size=answer_size((one, of))))
    out = {}
    for name, xs in res.items():
        banded = name in ("overlap", IDTRACK)  # a band states no one release
        st = [x for x in xs if x["stated"]]
        out[name] = dict(lists=len(xs), series=len({x["series"] for x in xs}),
                         denominator="the lists the route answered (against the stated releases: the stated lists "
                                     "among them)",
                         in_overlap_band=unit_share(xs, lambda x: x["in_band"]),
                         stated_exact=None if banded else unit_share(st, lambda x: x["exact"]),
                         stated_in_answer_set=unit_share(st, lambda x: x["in_set"]),
                         mean_answer_set=round(sum(x["size"] for x in st) / len(st), 2) if st else None)
    return out


def guessers_common(rows_, route=lambda name: True):
    """The routes `route` keeps scored against the stated releases on like denominators, per organism of `rows_`
    (`part_guessers`, `by_organism`): `every_stated`, each route that supports the organism (`supports`) over every
    stated list of the organism, a list it did not answer counted as not held; `common`, each pair of those routes
    (`<a>|<b>`, in order) and all of them together (`all`), on the stated lists that each route of the group answered.
    `all_organisms` pools the organisms in the same form: each route over every stated list of the organisms it
    supports, and each group of routes on the stated lists of the organisms that every route of the group supports
    (`organisms`) that each of them answered.

    Each route on its lists, one rule for every route: `stated_in_answer_set` and `stated_exact` (`part_guessers`);
    `answer_set_median`, the median number of releases in the route's answer set on those lists (`answer_size`: a
    tie's size, a band's span), over the lists it answered (a list it did not answer has no answer set, and is left
    out rather than counted as a set of none); and `stated_in_set_within`, the share of the lists whose answer set
    holds the stated release and is at most `WITHIN` releases (a list not answered is not held). A series gives
    several lists, so every interval is the bootstrap over series (`unit_share`, `unit_median`)."""
    import itertools

    def scored(name, rs):
        xs = []
        for r in rs:
            answered = name in r["answers"]
            in_set, exact = held_by(r["answers"][name], r["stated"]) if answered else (False, False)
            xs.append(dict(series=r["series"], in_set=in_set, exact=exact,
                           size=answer_size(r["answers"][name]) if answered else None))
        exact = None if name in ("overlap", IDTRACK) else unit_share(xs, lambda x: x["exact"])
        return dict(stated_in_answer_set=unit_share(xs, lambda x: x["in_set"]), stated_exact=exact,
                    answer_set_median=unit_median((x["series"], x["size"]) for x in xs if x["size"] is not None),
                    stated_in_set_within=unit_share(xs, lambda x: x["in_set"] and x["size"] <= WITHIN))

    def compared(stated, names, pooled):
        def of(group):  # the stated lists of the organisms every route of the group supports
            return [r for r in stated if all(supports(n, r["organism"]) for n in group)]
        every = {n: dict(scored(n, of([n])), answered=sum(1 for r in of([n]) if n in r["answers"])) for n in names}
        common = {}
        for group in [list(p) for p in itertools.combinations(names, 2)] + [names]:
            rs = [r for r in of(group) if all(n in r["answers"] for n in group)]
            key = "all" if len(group) == len(names) and len(names) != 2 else "|".join(group)
            where = {"organisms": sorted({r["organism"] for r in of(group)})} if pooled else {}
            common[key] = dict(lists=len(rs), **({"routes": group} if key == "all" else {}), **where,
                               **{n: scored(n, rs) for n in group})
        scope = "the organisms it supports" if pooled else "the organism"
        return dict(routes=names, stated_lists=len(stated),
                    every_stated=dict(every, denominator=f"every stated list of {scope}; a list the route did not "
                                                         "answer is not held"),
                    common=dict(common, denominator="the stated lists that every route of the group answered"
                                + (", of the organisms every route of the group supports" if pooled else "")))
    out = {}
    for org in sorted({r["organism"] for r in rows_}):
        stated = [r for r in rows_ if r["organism"] == org and r["stated"]]
        out[org] = compared(stated, [n for n in ROUTES if route(n) and supports(n, org)], False)
    orgs = sorted({r["organism"] for r in rows_})
    names = [n for n in ROUTES if route(n) and any(supports(n, o) for o in orgs)]
    return dict(by_organism=out, all_organisms=compared([r for r in rows_ if r["stated"]], names, True))


def halves(keyed, test):
    """{all, open, sealed, both}: wilson(k, n) over the units `keyed` ({series accession: value}) for which
    `test(value)`: every unit (`all`), and each half of the fold (`halves.every_half`: the sealed half and both without
    the survey's series seen before the freeze), each with its judged units and the units left out."""
    items = [dict(series=a, value=v) for a, v in keyed.items()]

    def count(xs):
        return wilson(sum(1 for x in xs if test(x["value"])), len(xs))
    return dict(all=count(items), **H.every_half(items, count))


def list_form(l):
    """ids_and_symbols, ids_only, symbols_only, another_catalog (NCBI, RefSeq, FlyBase, WormBase), unread."""
    f = l.get("form") or ""
    if f == "ensembl":
        return "ids_and_symbols" if l.get("symbol_column") is not None else "ids_only"
    if f == "symbols":
        return "symbols_only"
    if f.startswith("other:"):
        return "another_catalog"
    return "unread"


def part_front(series_by, stated_by, lists, ov_all, ov, srel, key_series, key_of, rdates):
    """The numbers the first page asks of the census (each with its denominator, its interval, the halves apart)."""
    out = {}
    # 1. series whose samples date to more than one release (two of their lists' bands do not meet), and how far
    # apart (the series' distance: the largest distance between two of its lists' bands, `bands.spread`)
    multi = {acc: r for (acc, org), r in srel.items() if r["lists"] >= 2}
    out["mixed_series"] = dict(halves=halves(multi, lambda r: r["mixed"]),
                               every_sample=halves({a: r for a, r in multi.items() if (series_by.get(a) or {}).get("every_sample")},
                                                   lambda r: r["mixed"]),
                               releases_apart=dict(sorted(collections.Counter(r["spread"] for r in multi.values()
                                                                              if r["mixed"]).items())))
    # 2. forms of the lists, per series (a series with lists of two forms counts under each)
    forms_by = collections.defaultdict(set)
    for l in lists:
        if not l.get("problem"):
            forms_by[l["series"]].add(list_form(l))
    out["forms_by_series"] = {f: halves(dict(forms_by), lambda v, f=f: f in v)
                              for f in ("ids_and_symbols", "ids_only", "symbols_only", "another_catalog", "unread")}
    out["forms_lists"] = dict(collections.Counter(list_form(l) for l in lists if not l.get("problem")))
    out["no_gene_ids"] = halves(dict(forms_by), lambda v: not v & {"ids_and_symbols", "ids_only"})
    out["no_means_to_know_the_release"] = None  # filled below from the statements
    # 3 and 6. whose date it is; the assembly
    st = {a: s for a, s in stated_by.items() if a in series_by and s.get("stated") is not None}
    out["statements"] = dict(states_release=halves(st, lambda s: classify_statement(s) == "states_release"),
                             names_reference=halves(st, lambda s: classify_statement(s) == "names_reference"),
                             assembly_only=halves(st, lambda s: classify_statement(s) == "neither" and bool(s.get("assemblies"))),
                             names_an_assembly=halves(st, lambda s: bool(s.get("assemblies"))),
                             nothing=halves(st, lambda s: classify_statement(s) == "neither" and not s.get("assemblies")))
    out["no_means_to_know_the_release"] = halves(st, lambda s: classify_statement(s) == "neither")
    names = {}
    for k, ser in key_series.items():
        if len(ser) >= PA.SHARED:
            txt = collections.Counter(e["text"] for a in ser for rl in ((stated_by.get(a) or {}).get("releases") or {}).values()
                                      for ev in rl.values() for e in ev[:1] if e["pattern"] in REFERENCE_PATTERNS)
            d = next(d for d in ov if d["series"] in ser and idset_key(d) == k)
            names[k] = dict(series=len(ser), organism=d["organism"], band=list(B.ends(list_band(d))),
                            genes=d.get("ids_n") or d.get("symbols_n"), named_by_deposits=txt.most_common(3))
    dated_series = {a for (a, o) in srel}
    packaged = {a for a in dated_series if any(len(key_series.get(k, ())) >= PA.SHARED for o in ("homo_sapiens", "mus_musculus",
                "sus_scrofa", "macaca_mulatta", "macaca_fascicularis") for k in key_of.get((a, o), []))}
    out["packaged_references"] = dict(series=halves({a: a in packaged for a in dated_series}, bool), keys=len(names),
                                      top=sorted(names.values(), key=lambda x: -x["series"])[:25])
    # 4. widths, the blind check with its widths, the arbiter, the lists not dated
    out["widths_all_lists"] = dict(sorted(collections.Counter(len(list_band(d)) for d in ov_all
                                                              if list_band(d)).items()))
    scored = []
    for d in ov:
        stx = stated_by.get(d["series"]) or {}
        rel = stated_releases_of(stx, d["organism"]) if stx.get("stated") else {}
        band = list_band(d)
        for r, ev in rel.items():
            r = int(r)
            if r > MAX_RELEASE or not band:
                continue
            g37 = any(GRCH37.search(e["text"]) for e in ev)
            scored.append(dict(series=d["series"], list=d["list"], key=idset_key(d), stated=r,
                               held=B.holds(band, r) or (g37 and B.holds(band, 75)), width=len(band),
                               band_lo=band[0], band_hi=band[-1]))
    def blind(xs):
        return dict(lists_held=unit_share(xs, lambda c: c["held"]),
                    lists_held_within=unit_share(xs, lambda c: c["held"] and c["width"] <= WITHIN),
                    width_of_hits=dict(sorted(collections.Counter(c["width"] for c in xs if c["held"]).items())),
                    width_of_misses=dict(sorted(collections.Counter(c["width"] for c in xs if not c["held"]).items())),
                    series=len({c["series"] for c in xs}),
                    series_contradicted=wilson(len({c["series"] for c in xs if not c["held"]}),
                                               len({c["series"] for c in xs})))
    out["blind_check"] = dict(all=blind(scored), **H.every_half(scored, blind))
    # the arbiter: a contradicted list whose id set is a packaged reference that other deposits name as a vendor's package
    miss = [c for c in scored if not c["held"]]
    arb = agrees = 0
    org_of = {d["list"]: d["organism"] for d in ov}
    for c in miss:
        n = names.get(c["key"])
        if n and n["named_by_deposits"]:
            arb += 1
            # the release the reference's own name gives (the vendor's table), read from its most common naming
            org = org_of.get(c["list"])
            rs = set()
            for name_, groups, _hit in ST.matches(n["named_by_deposits"][0][0]):
                r = ST.releases_of(name_, groups, [org]).get(org)
                rs.update(r if isinstance(r, list) else ([r] if r else []))
            band = [d for d in ov if d["list"] == c["list"]]
            b = list_band(band[0]) if band else []
            agrees += int(any(B.holds(b, x) for x in rs))
    out["arbiter"] = dict(contradicted_lists=len(miss), contradicted_series=len({c["series"] for c in miss}),
                          with_a_packaged_reference=sum(1 for c in miss if c["key"] in names),
                          with_a_vendor_named_reference=arb,
                          arbiter_agrees_with_the_dating=agrees,
                          rule="a contradicted list is arbitrated when its id set is a packaged reference (found in at least "
                               f"{PA.SHARED} series) that deposits name as a 10x package: the reference itself, id for id, "
                               "says which release the list is")
    dated_lists = {d["list"] for d in ov_all}
    why = collections.Counter()
    for l in lists:
        if l["list"] in dated_lists:
            continue
        if l.get("problem"):
            why["unreadable"] += 1
        elif list_form(l) == "another_catalog":
            why[f"another_catalog:{l.get('form')}"] += 1
        elif not l.get("organism"):
            why["no_organism"] += 1
        elif l["organism"] not in ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis"):
            why["organism_without_tables"] += 1
        else:
            why["nothing_found_in_any_release"] += 1
    out["not_dated"] = dict(lists=sum(why.values()), of=len(lists), why=dict(why.most_common()),
                            partial=sum(1 for d in ov_all if not whole(d) and not grch37_frozen(d)),
                            grch37=sum(1 for d in ov_all if grch37_frozen(d)))
    return out


def part_classes(lists):
    """The features that are not Ensembl genes of the list's organism, as a table of classes (never on the release
    axis): per class the lists that hold any and the rows; and the lists whose form is not Ensembl's."""
    rows_ = collections.Counter()
    holding = collections.Counter()
    for l in lists:
        for k, v in (l.get("set_apart") or {}).items():
            rows_[k] += v
            holding[k] += 1
    forms = collections.Counter(l.get("form") or l.get("problem") or "unread" for l in lists)
    return dict(lists=len(lists), classes={k: dict(lists=holding[k], rows=rows_[k]) for k in sorted(rows_)},
                forms=dict(forms.most_common()))


def part_labels(series):
    lab = last_by(rows("labels.jsonl"), "accession")
    xs = [lab[s["accession"]] for s in series if s["accession"] in lab]
    reach = {s["accession"]: s["reach"] for s in series}
    out = dict(series=len(xs), labelled=wilson(sum(1 for x in xs if x["labelled"]), len(xs)),
               with_h5ad=sum(1 for x in xs if x["n_h5ad"]), with_metadata_table=sum(1 for x in xs if x["n_metadata_tables"] and x["matrix"]),
               labelled_and_reachable=sum(1 for x in xs if x["labelled"] and reach.get(x["accession"]) in ("alone", "range")),
               by_organism=dict(collections.Counter((x.get("organisms") or ["?"])[0] for x in xs if x["labelled"]).most_common(8)))
    return out


def part_fields():
    ff = rows("file_fields.jsonl")
    keys = collections.Counter(k for f in ff for k in f.get("fields") or {})
    genomes = collections.Counter(g for f in ff for g in (f.get("fields") or {}).get("matrix/features/genome", []))
    soft = collections.Counter(v for f in ff for k, v in (f.get("fields") or {}).items() if "software" in k.lower())
    return dict(files=len(ff), problems=sum(1 for f in ff if f.get("problem")), keys=dict(keys.most_common(20)),
                genomes=dict(genomes.most_common(20)), software=dict(soft.most_common(20)))


def part_frame2(label):
    rec = lambda n: os.path.join(S.records_root(), "arrayexpress", n)  # noqa: E731
    st = CE.read_rows(rec("studies.jsonl"))
    own = [x for x in st if not x.get("geo_import")]
    c = collections.Counter(x["reach"] for x in own)
    stated = CE.read_rows(rec("stated.jsonl"))
    ov = overlap_datings("arrayexpress")
    srel = series_releases(ov)
    rel_dates = {}
    return dict(studies=len(st), geo_imports=len(st) - len(own), own=len(own), reach=dict(c),
                reachable=wilson(c["alone"] + c["range"], len(own)), lists=len(CE.read_rows(rec("lists.jsonl"))),
                stated=wilson(sum(1 for x in stated if x.get("stated")), len(stated)),
                dated_series=len(srel), mixed_series=sum(1 for r in srel.values() if r["mixed"]),
                releases=dict(collections.Counter(series_release(r) for r in srel.values()).most_common()))


def part_bulk(rdates):
    """The bulk RNA-seq stratum, apart: its sample's reach, forms, statements, and its whole lists dated by overlap:
    the releases and the age (to the first public date) of its series."""
    rec = lambda n: os.path.join(S.records_root(), "bulk", n)  # noqa: E731
    ser = {r["accession"]: r for r in CE.read_rows(rec("series.jsonl"))}
    lists = CE.read_rows(rec("lists.jsonl"))
    st = {r["accession"]: r for r in CE.read_rows(rec("stated.jsonl"))}
    ov = [d for d in overlap_datings("bulk") if d["series"] in ser]
    wl = [d for d in ov if whole(d) and not grch37_frozen(d)]
    srel = series_releases(wl)
    ages = []  # (series, age): one per series and organism (the medians' intervals: the bootstrap over series)
    for (acc, org), r in srel.items():
        p = (ser.get(acc) or {}).get("pdat")
        if p and series_release(r) in rdates:
            ages.append((acc, B.age_months(series_release(r), p, rdates)))
    return dict(series=len(ser), with_count_table=wilson(sum(1 for s in ser.values() if s.get("tables")), len(ser)),
                fetched=sum(1 for s in ser.values() if s.get("fetched")),
                forms=dict(collections.Counter(l.get("form") for l in lists).most_common()),
                dated_lists=len(ov), whole_lists=len(wl), dated_series=len(srel),
                states_release=wilson(sum(1 for s in st.values() if classify_statement(s) == "states_release"), len(st)),
                names_reference=wilson(sum(1 for s in st.values() if classify_statement(s) == "names_reference"), len(st)),
                age=years(unit_median(ages)),
                mixed_series=sum(1 for r in srel.values() if r["mixed"]),
                releases=dict(sorted(collections.Counter(series_release(r) for r in srel.values()).items())),
                age_by_year={y: years(unit_median((a, B.age_months(series_release(r), ser[a]["pdat"], rdates))
                                                  for (a, o), r in srel.items() if ser[a].get("pdat", "")[:4] == y
                                                  and series_release(r) in rdates))
                             for y in sorted({ser[a]["pdat"][:4] for (a, o) in srel if ser[a].get("pdat")})})


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--label", required=True, help="idtrack-<version>: the folder of IDTrack's version under test")
    ap.add_argument("--release-dates", required=True)
    ap.add_argument("--day", default="2026-11-30")
    ap.add_argument("--parts", default="all")
    a = ap.parse_args(argv)
    parts = set(a.parts.split(",")) if a.parts != "all" else None
    universe = CE.F.read_jsonl(os.path.join(S.records_root(), f"universe_{a.day}.jsonl"))
    series_by = last_by(rows("series.jsonl"), "accession")
    series = list(series_by.values())
    stated_by = last_by(rows("stated.jsonl"), "accession")
    lists = list(last_by(rows("lists.jsonl"), "list").values())
    ov_all = [d for d in overlap_datings() if d["series"] in series_by]
    ov = [d for d in ov_all if whole(d) and not grch37_frozen(d)]  # dating is claimed for whole lists only
    whole_lists = {d["list"] for d in ov}
    idt = [d for d in datings(a.label) if d["series"] in series_by and d["list"] in whole_lists]
    idt_cells = H.cells(idt)  # IDTrack's dating by half: the published file's open half, the sealed file's others
    pdat = {acc: s["pdat"] for acc, s in series_by.items() if s.get("pdat")}
    with open(a.release_dates) as fh:
        rdates = {r["release"]: (r["year"], r["month"]) for r in json.load(fh)["releases"]}
    srel = series_releases(ov)  # the primary dating: by overlap, no graph
    srel_idt = series_releases(idt)
    out = dict(label=a.label, series=len(series), lists=len(lists), dated_by_overlap=len(ov_all), whole_lists=len(ov),
               contents_by_overlap=len({d["content"] for d in ov}),
               dated_series=len({k[0] for k in srel}), lists_fetched=len(CE.fetch_rows()),
               fold_rule=f"sealed when int(sha256('{FO.SALT}' + series)[:8], 16) is odd; the sealed half and both "
                         "leave out the survey's units seen before the freeze")
    sealed_out = {}  # the summaries of IDTrack's dating on the halves held out: analysis_<label>_sealed.json
    instrument = dict(label=a.label)  # IDTrack's dating as the instrument over both halves: dating_<label>.json

    def by_half(name, published, sealed):
        out.update({f"{name}_{h}": v for h, v in published.items()})
        sealed_out.update({f"{name}_{h}": v for h, v in sealed.items()})
    by_half("dated_by_idtrack", *H.summarise(idt, lambda rs: dict(lists=len(rs))))
    want = lambda p: parts is None or p in parts  # noqa: E731
    if want("reach"):
        out["reach"] = part_reach(series, universe)
    if want("stated"):
        out["stated"] = part_stated(list(stated_by.values()), series)
        out["reading_lists"] = reading_lists(list(stated_by.values()), series)
    if want("releases"):
        out["releases_by_year"] = part_releases(srel, pdat)
        instrument["releases_by_year_idtrack"] = part_releases(srel_idt, pdat)
    if want("age"):
        out["age"], _ = part_age(srel, series_by, stated_by, rdates, None)
        instrument["age_idtrack"], _ = part_age(srel_idt, series_by, stated_by, rdates, None)
    if want("validation"):
        scored = lambda c: c["held"] is not None  # noqa: E731
        checks = validation_checks(ov, stated_by)
        out["validation_overlap"] = validation_summary(checks)
        out.update({f"validation_overlap_{h}": v for h, v in
                    H.every_half(checks, validation_summary, judged=scored).items()})
        by_half("validation_idtrack", *H.summarise(validation_checks(idt, stated_by), validation_summary,
                                                   judged=scored))
    if want("mixtures"):
        out["mixtures"] = part_mixtures(srel, series_by)
        instrument["mixtures_idtrack"], sealed_out["mixtures_idtrack"] = mixtures_listed(
            part_mixtures(srel_idt, series_by))
    key_series, key_of = {}, {}
    if want("coverage") or want("pairs") or want("figure"):
        out["coverage"], key_series, key_of = part_coverage(ov, srel, stated_by)
    if want("figure"):
        out["figure1"] = figure_table(srel, series_by, stated_by, rdates, key_of, key_series, srel_idt)
    if want("partial"):
        out["partial"] = part_partial(ov_all, stated_by)
    if want("band_cost"):
        by_half("band_cost_idtrack", *H.collect(idt_cells, part_band_cost(idt_cells, a.label)))
    if want("year_reading"):
        by_half("year_reading", *H.collect(idt_cells, part_year_reading(idt_cells, pdat, a.label),
                                           judged=lambda d: d["series"] in pdat and learning_half(d["series"]) == 1))
    if want("pairs"):
        out["pairs"] = part_pairs(ov, key_series)
    if want("flags"):
        by_half("flags", *H.collect(idt_cells, part_flags(idt_cells, pdat, a.label),
                                    judged=lambda d: pdat.get(d["series"], "")[:4] in RECENT))
    if want("front"):
        if not key_series:
            _, key_series, key_of = part_coverage(ov, srel, stated_by)
        out["front"] = part_front(series_by, stated_by, lists, ov_all, ov, srel, key_series, key_of, rdates)
    if want("guessers"):
        published, sealed = part_guessers(ov, idt, stated_by)
        out.update(published)
        sealed_out.update(sealed)
    if want("classes"):
        out["classes"] = part_classes(lists)
    if want("labels"):
        out["labels"] = part_labels(series)
    if want("fields"):
        out["file_fields"] = part_fields()
    if want("bulk"):
        out["bulk"] = part_bulk(rdates)
    if want("frame2"):
        out["arrayexpress"] = part_frame2(a.label)
    if want("export"):
        out["pairs_tables"] = export_pairs(ov)
    path = CE.rec(f"analysis_{a.label}.json")
    for p, o in ((path, out), (SP.sealed_name(path), dict(label=a.label, fold_rule=out["fold_rule"], **sealed_out)),
                 (CE.rec(f"dating_{a.label}.json"), instrument)):
        if parts is not None and os.path.exists(p):  # a run of some parts updates the others' file
            with open(p) as fh:
                o = dict(json.load(fh), **o)
        with open(p + ".tmp", "w") as fh:
            json.dump(o, fh, indent=1, sort_keys=True, default=str)
        os.replace(p + ".tmp", p)
    print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
