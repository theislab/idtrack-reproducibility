"""One release from a band (experiments/bands.py): the rules every experiment applies to a dated band."""
import datetime

import pytest

from idtrack_reproducibility.experiments import bands as B


class Range:
    """IDTrack 0.2.0's ReleaseRange, as far as the rules read it."""

    def __init__(self, first, last):
        self.first, self.last = first, last


def test_a_band_in_any_of_its_forms_is_read_as_its_span():
    assert B.ends([98, 96, 97]) == (96, 98) and B.ends((93,)) == (93, 93) and B.ends(93) == (93, 93)
    assert B.ends("74-75") == (74, 75) and B.ends("98") == (98, 98) and B.ends(Range(80, 84)) == (80, 84)
    assert B.ends(None) is None and B.ends([]) is None and B.ends("") is None
    assert (B.oldest([90, 92]), B.newest([90, 92])) == (90, 92) and B.newest(None) is None
    # a band with a gap is read as its span: the gap's release is in it
    assert B.holds([90, 92], 91) and not B.holds([90, 92], 93) and not B.holds(None, 91)


def test_two_bands_meet_where_their_spans_share_a_release():
    assert B.meet([90, 92], [92, 95]) and B.meet("90-95", [93]) and not B.meet([90, 91], [92, 93])
    assert not B.meet(None, [90])
    assert B.intersection([[88, 92], [90, 95], "91-99"]) == (91, 92)
    assert B.intersection([[88, 90], [91, 95]]) is None and B.intersection([]) is None
    assert B.intersection([[90], None]) is None


def test_the_distance_is_the_least_number_of_releases_apart():
    assert B.distance([90, 92], [92, 98]) == 0  # they meet
    assert B.distance([90, 92], [100]) == 8 == B.distance([100], [90, 92])  # newer's oldest minus older's newest
    assert B.distance(None, [90]) is None
    # a series' distance: the largest between two of its lists
    assert B.spread([[90, 92], [95, 96], [91, 93]]) == 3 and B.spread([[90, 95]]) == 0 and B.spread([]) is None


def test_the_older_of_two_bands():
    assert B.older([90, 95], [92, 96]) == -1 and B.older([92, 96], [90, 95]) == 1
    assert B.older([88, 95], [90, 95]) == -1  # the same newest release: the lower oldest is the older
    assert B.older([90, 95], "90-95") is None  # equal bands are not ordered
    with pytest.raises(ValueError):
        B.older(None, [90])


def test_an_age_in_months_from_a_release_date():
    dates = {98: (2019, 9), 110: datetime.date(2023, 7, 17)}
    assert B.age_months(98, "2020-03-02", dates) == 6
    assert B.age_months(110, "2023-07-30", dates) == 0
    assert B.age_months(99, "2020-03-02", dates) is None and B.age_months(None, "2020-03-02", dates) is None
