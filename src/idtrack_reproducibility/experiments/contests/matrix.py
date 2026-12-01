"""Which truth may judge which statement: the one function every contest calls before it joins a truth to a statement.

A truth made of one of a statement's origins cannot judge that statement: within one assembly, an alignment of the
transcripts and recounted molecules locate a gene as its coordinates do, so neither may judge an answer of place there;
a committee's record attached by Ensembl is the attachment the keys statement reads, so the committees may not judge
keys through a committee's record; an authority's current file may not judge that authority's own record of its own
identifier (its dated archives, which the package never reads, may). Through a chain of assemblies, the alignment of
the transcripts and the chain are two instruments of one notion (where a sequence lies): sequence may judge place
there where place selects among genes another origin named, said as such; where place names a gene alone (the record
and the content silent), the two agree nearly by construction and the comparison is printed as agreement, never as
accuracy. A cell that is forbidden cannot be computed: `judge` raises.

The cells (docs/experiments/contests.md, "Which truth may judge which statement"):

| statement | sequence | molecules | committees | expression | primers |
| --- | --- | --- | --- | --- | --- |
| record, content | accuracy | accuracy | accuracy | accuracy | accuracy |
| place, one assembly | forbidden | forbidden | accuracy | accuracy | accuracy |
| place through a chain, selecting | same notion | accuracy | accuracy | accuracy | accuracy |
| place through a chain, naming alone | agreement | accuracy | accuracy | accuracy | accuracy |
| keys through a committee's record | accuracy | accuracy | forbidden | accuracy | accuracy |
| keys through another record | accuracy | accuracy | accuracy | accuracy | accuracy |
| an authority's own record | accuracy | accuracy | dated archives only | accuracy | accuracy |
"""

TRUTHS = ("sequence", "molecules", "committees", "committees_archive", "expression", "primers")
# Rows: (statement, how) -> {truth: use}. A truth absent from a row is forbidden for it.
ACCURACY, SAME_NOTION, AGREEMENT = "accuracy", "same_notion", "agreement"
_ALL = {t: ACCURACY for t in TRUTHS}
CELLS = {
    ("record", None): dict(_ALL),
    ("content", None): dict(_ALL),
    ("place", "same"): {t: ACCURACY for t in ("committees", "committees_archive", "expression", "primers")},
    ("place", "chain_selecting"): dict(_ALL, sequence=SAME_NOTION),
    ("place", "chain_alone"): dict(_ALL, sequence=AGREEMENT),
    ("keys", "committee"): {t: ACCURACY for t in TRUTHS if t not in ("committees", "committees_archive")},
    ("keys", "other"): dict(_ALL),
    ("authority", None): {t: ACCURACY for t in TRUTHS if t != "committees"},
}
LABELS = {
    ACCURACY: "accuracy",
    SAME_NOTION: "accuracy, said: another instrument of the same notion",
    AGREEMENT: "agreement between two alignments, never accuracy",
}


class ForbiddenCell(Exception):
    """A truth asked to judge a statement made of one of its own origins."""


def row(statement, relation=None, how=None):
    """The row of a statement: place by its relation of assemblies (`same`, `chain`) and whether it selects among
    genes another origin named or names a gene alone; keys by the record they go through (`committee`, `other`)."""
    if statement == "place":
        if relation == "same":
            return ("place", "same")
        if relation == "chain":
            if how not in ("selecting", "alone"):
                raise ValueError("place through a chain needs how=`selecting` or `alone`")
            return ("place", f"chain_{how}")
        raise ForbiddenCell(f"place cannot be compared across assemblies without a chain (relation {relation!r})")
    if statement == "keys":
        if how not in ("committee", "other"):
            raise ValueError("keys need how=`committee` or `other`")
        return ("keys", how)
    if statement in ("record", "content", "authority"):
        return (statement, None)
    raise ValueError(f"unknown statement {statement!r}")


def judge(truth, statement, relation=None, how=None, use=ACCURACY):
    """The use a truth may make of a statement, or `ForbiddenCell`. `use=ACCURACY` (a share right, what a bar reads)
    is refused on a cell that allows agreement only."""
    if truth not in TRUTHS:
        raise ValueError(f"unknown truth {truth!r}")
    cell = CELLS[row(statement, relation, how)].get(truth)
    if cell is None:
        raise ForbiddenCell(f"{truth} may not judge {statement} ({relation or '-'}, {how or '-'})")
    if use == ACCURACY and cell == AGREEMENT:
        raise ForbiddenCell(f"{truth} may compare {statement} ({relation}, {how}) as agreement only, never accuracy")
    return cell


def allowed(truth, statement, relation=None, how=None, use=ACCURACY):
    """`judge` without the exception: the cell, or None where it is forbidden."""
    try:
        return judge(truth, statement, relation, how, use)
    except ForbiddenCell:
        return None


def table():
    """The matrix as rows for printing: statement, how, then one column per truth."""
    names = {("record", None): "record", ("content", None): "content", ("place", "same"): "place, one assembly",
             ("place", "chain_selecting"): "place through a chain, selecting among genes named",
             ("place", "chain_alone"): "place through a chain, naming a gene alone",
             ("keys", "committee"): "keys through a committee's record", ("keys", "other"): "keys through another record",
             ("authority", None): "an authority's own record of its own identifier"}
    out = []
    for k, cells in CELLS.items():
        out.append(dict(statement=names[k], **{t: LABELS.get(cells.get(t), "forbidden") for t in TRUTHS}))
    return out
