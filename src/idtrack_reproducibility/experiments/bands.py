"""One release from a band: the rules every experiment applies where a dated list's band of releases meets something
that needs one release, a comparison of two datings or an age (docs/experiments/survey.md, "One release from a
band").

A dating is a band: the releases a list cannot tell apart (IDTrack 0.2.0's `ListDate.range`, written `a-b`; 0.1's
band of releases; a dating by overlap's band). A band is read as its span, from its oldest to its newest release: a
release inside the span is in the band, whether or not the dating counted it among the best-fitting releases (0.2.0's
range is that span). The rules:

- **the band is the datum**: a row carries its oldest and newest release (`band_lo`, `band_hi`), never one release
  standing for it;
- **one release where something needs one** (a gene set of one release, a file fetched at one release, an age): the
  band's newest (`newest`), with the oldest beside it where a table shows it;
- **two datings meet** when their spans share a release (`meet`): two lists date to one release when their bands
  meet, and a series mixes releases when two of its lists' bands do not;
- **the distance** between two datings (`distance`): the least number of releases apart, zero where they meet, else
  from the newer band's oldest release to the older band's newest; a series' distance is the largest among its lists
  (`spread`);
- **the older of two** (`older`): the one whose newest release is lower, then whose oldest is lower; two equal bands
  are not ordered;
- **an age** (`age_months`): the months from a release's date to a date.
"""

import numbers

__all__ = ["age_months", "distance", "ends", "holds", "intersection", "meet", "newest", "oldest", "older", "spread"]


def ends(band):
    """(oldest, newest) of a band, or None for no band. A band is an iterable of releases (any order), one release,
    a text `a-b` or `a` (a stored range or release), or IDTrack 0.2.0's `ReleaseRange` (its `first` and `last`)."""
    if band is None:
        return None
    if hasattr(band, "first") and hasattr(band, "last"):
        return int(band.first), int(band.last)
    if isinstance(band, numbers.Integral):
        return int(band), int(band)
    if isinstance(band, str):
        text = band.strip()
        if not text:
            return None
        lo, _, hi = text.partition("-")
        return int(lo), int(hi or lo)
    releases = [int(r) for r in band]
    return (min(releases), max(releases)) if releases else None


def oldest(band):
    """The band's oldest release, or None."""
    e = ends(band)
    return None if e is None else e[0]


def newest(band):
    """The band's newest release, or None: the one release taken from a band where something needs one."""
    e = ends(band)
    return None if e is None else e[1]


def holds(band, release):
    """The release lies in the band's span."""
    e = ends(band)
    return e is not None and release is not None and e[0] <= int(release) <= e[1]


def meet(a, b):
    """The two bands' spans share a release."""
    ea, eb = ends(a), ends(b)
    return ea is not None and eb is not None and ea[0] <= eb[1] and eb[0] <= ea[1]


def intersection(bands):
    """(oldest, newest) of the releases every band's span holds, or None where two of them do not meet (or no band
    is given)."""
    spans = [ends(b) for b in bands]
    if not spans or any(s is None for s in spans):
        return None
    lo, hi = max(s[0] for s in spans), min(s[1] for s in spans)
    return (lo, hi) if lo <= hi else None


def distance(a, b):
    """The least number of releases between two bands: 0 where they meet, else the newer band's oldest release minus
    the older band's newest."""
    ea, eb = ends(a), ends(b)
    if ea is None or eb is None:
        return None
    return max(0, ea[0] - eb[1], eb[0] - ea[1])


def spread(bands):
    """A series' distance: the largest distance between two of its lists' bands (0 for one band, None for none). On
    spans it is the newest oldest release minus the oldest newest release, where positive."""
    spans = [ends(b) for b in bands]
    spans = [s for s in spans if s is not None]
    if not spans:
        return None
    return max(0, max(s[0] for s in spans) - min(s[1] for s in spans))


def older(a, b):
    """-1 where band `a` is the older, 1 where `b` is, None where the two bands are equal (not ordered): the older is
    the one whose newest release is lower, then whose oldest is lower."""
    ea, eb = ends(a), ends(b)
    if ea is None or eb is None:
        raise ValueError("two bands are ordered only where both are given")
    ka, kb = (ea[1], ea[0]), (eb[1], eb[0])
    return None if ka == kb else (-1 if ka < kb else 1)


def age_months(release, deposited, dates):
    """The months from the month of a release's date to the month of `deposited` (an ISO date, `YYYY-MM...`), or None
    where the release has no date. `dates` maps a release to its date: a (year, month) pair, or an object with `year`
    and `month` (IDTrack's `releases.release_dates()`)."""
    if release is None or not deposited:
        return None
    d = dates.get(int(release))
    if d is None:
        return None
    year, month = (d.year, d.month) if hasattr(d, "year") else (int(d[0]), int(d[1]))
    return (int(deposited[:4]) - year) * 12 + int(deposited[5:7]) - month
