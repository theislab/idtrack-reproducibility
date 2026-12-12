"""The paper's numbers: the paper as a whole, the halves of every accuracy set side by side and the scorecard
(`keys`)."""
from __future__ import annotations

from idtrack_reproducibility.paper import design, halves, scorecard
from idtrack_reproducibility.paper import values as V
from idtrack_reproducibility.paper.numbers import Declare


def declare(d: Declare) -> None:
    """Declare this part's numbers."""
    d.table("halves.rows", halves.FILE, V.count(), "none", "summary", column="key", reduce="count",
            note="the accuracies of IDTrack the paper states, each set beside its open half")
    d.table("halves.compared", halves.FILE, V.count(), "sealed", "summary", column="differs",
            where={"differs": {"at_least": 0}}, reduce="count",
            note="of them, those with a difference of sealed minus open: 30 judged units on either half")
    d.table("halves.differ", halves.FILE, V.count(), "sealed", "summary", column="differs",
            where={"differs": {"at_least": 1}}, reduce="count",
            note="of the compared ones, those whose 95% interval of sealed minus open excludes zero")
    d.table("halves.expected", halves.FILE, V.number(1), "sealed", "summary", column="differs",
            where={"differs": {"at_least": 0}}, reduce="count", scale=0.05,
            note="the number of the compared ones expected to differ by chance alone, one in twenty")
    d.design("scorecard.margin_points", V.count(), "SCORECARD", "margin_points",
             note="the scorecard's margin, in percentage points, fixed before the fold is opened")
    d.design("scorecard.kinds", V.count(), "SCORECARD", "rows", "#", note="the kinds of identifier of the scorecard")
    d.design("scorecard.tasks", V.count(), "TASKS", "#", note="the real tasks of the display of tasks")
    d.table("scorecard.kinds_within_margin", scorecard.FILE, V.count(), "sealed", "summary", column="verdict",
            where={"verdict": ["ahead", "within"]}, reduce="count",
            note="the kinds of identifier for which one call is ahead of the careful route or within the margin")
    d.table("scorecard.kinds_judged", scorecard.FILE, V.count(), "sealed", "summary", column="verdict",
            where={"verdict": ["ahead", "within", "between", "behind"]}, reduce="count",
            note="the kinds of identifier with a verdict: a careful route, a paired difference and 30 judged units")
    for row in design.SCORECARD["rows"]:
        if row.get("difference"):
            d.table(f"scorecard.verdict.{row['idtrack']}", scorecard.FILE, V.label(), "sealed", "summary",
                    column="verdict:text", where={"idtrack_key": row["idtrack"]},
                    note=f"the scorecard's verdict for {row['kind']}: the word the sentence that states it says")
