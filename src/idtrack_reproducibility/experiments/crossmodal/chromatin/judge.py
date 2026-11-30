"""The classes of the task `chromatin`: the one rule of `common.verdict`, after every answer is cut to the RNA
reference's genes (a gene score joins only an RNA feature; an answer outside the reference is no partner). The cut
answer replaces the line's answer, and `near_flag` marks an answer on another gene at the truth's place."""
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal.chromatin import units as U


def verdicts(units, lines):
    org = dict(zip(units["table"], units["organism"]))
    universe = {o: frozenset(C.read_tsv(U.rna_table(o))["id"]) for o in set(org.values())}
    cls, near, cut = [], [], []
    for table, a, t, s, n in zip(lines["table"], lines["answer"], lines["truth"], lines["truth_status"],
                                 lines["near"]):
        a = C.split(a) & universe[org[table]]
        t = C.split(t)
        v = C.verdict(a, t, s)
        cls.append(v or "undecided")
        near.append(int(v == "another" and bool(a) and a <= (C.split(n) | t)))
        cut.append(C.join(a))
    lines["answer"], lines["near_flag"] = cut, near
    return cls
