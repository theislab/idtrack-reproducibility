"""Which truth may judge which statement: the one function every contest calls before it joins a truth to a statement.

A truth made of one of a statement's origins cannot judge that statement: within one assembly, an alignment of the
transcripts and recounted molecules locate a gene as its coordinates do, so neither may judge an answer of place there;
a committee's record attached by Ensembl is the attachment the keys statement reads, so the committees may not judge
keys through a committee's record; an authority's current file may not judge that authority's own record of its own
identifier (its dated archives, which the package never reads, may). Through a chain of assemblies, the chain is an
alignment of the two assemblies and the sequence truth an alignment of the old transcripts to the later genome: the
two agree nearly by construction, so for every rule of place through a chain (the identical place, the nearest place
selecting among genes the record named) the sequence's verdict is printed as agreement of two alignments, never as
accuracy; the committees judge those rules. A cell that is forbidden cannot be computed: `judge` raises.

The cells (docs/experiments/contests.md, "Which truth may judge which statement"):

| statement | sequence | molecules | committees | expression | primers, lead variant |
| --- | --- | --- | --- | --- | --- |
| record, content | accuracy | accuracy | accuracy | accuracy | accuracy |
| place, one assembly | forbidden | forbidden | accuracy | accuracy | accuracy |
| place through a chain | agreement | accuracy | accuracy | accuracy | accuracy |
| keys through a committee's record | accuracy | accuracy | forbidden | accuracy | accuracy |
| keys through another record | accuracy | accuracy | accuracy | accuracy | accuracy |
| an authority's own record | accuracy | accuracy | dated archives only | accuracy | accuracy |
"""

TRUTHS = ("sequence", "molecules", "committees", "committees_archive", "expression", "primers", "lead_variant")
# Rows: (statement, how) -> {truth: use}. A truth absent from a row is forbidden for it.
ACCURACY, AGREEMENT = "accuracy", "agreement"
_ALL = {t: ACCURACY for t in TRUTHS}
CELLS = {
    ("record", None): dict(_ALL),
    ("content", None): dict(_ALL),
    ("place", "same"): {t: ACCURACY for t in ("committees", "committees_archive", "expression", "primers",
                                              "lead_variant")},
    ("place", "chain"): dict(_ALL, sequence=AGREEMENT),
    ("keys", "committee"): {t: ACCURACY for t in TRUTHS if t not in ("committees", "committees_archive")},
    ("keys", "other"): dict(_ALL),
    ("authority", None): {t: ACCURACY for t in TRUTHS if t != "committees"},
}
LABELS = {
    ACCURACY: "accuracy",
    AGREEMENT: "agreement between two alignments, never accuracy",
}


class ForbiddenCell(Exception):
    """A truth asked to judge a statement made of one of its own origins."""


def row(statement, relation=None, how=None):
    """The row of a statement: place by its relation of assemblies (`same`, `chain`); keys by the record they go
    through (`committee`, `other`)."""
    if statement == "place":
        if relation in ("same", "chain"):
            return ("place", relation)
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
             ("place", "chain"): "place through a chain",
             ("keys", "committee"): "keys through a committee's record", ("keys", "other"): "keys through another record",
             ("authority", None): "an authority's own record of its own identifier"}
    out = []
    for k, cells in CELLS.items():
        out.append(dict(statement=names[k], **{t: LABELS.get(cells.get(t), "forbidden") for t in TRUTHS}))
    return out
