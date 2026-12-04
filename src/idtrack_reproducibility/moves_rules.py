"""The moved lines of two modest runs, each classed by the rule that moved it: the later tree is asked each moved line
again, with `explain`, for what its answer says of itself.

Usage (the later tree's environment, its checkout first on the path):
    python -m idtrack_reproducibility.moves_rules --moves <moves_vs_<a>.tsv.gz> --organism <organism> --graph <graph>
        --out <tsv>

The classes, the first that holds:

- `given_release_by_form`: the line gives a release, and the later answer read the string by its form (`match` with
  `isoform`, `isoform_entry` or `embedded`);
- `given_release`: the line gives a release, any other move;
- `batch_copy`: one answer read the item as the copy of another item of its batch (`match` with `copy`), the other
  did not (a rule of a batch on what is a copy);
- `other_readings_added`: the same genes, the status or the notes differ, and the answer lists other readings;
- `former_name`: the earlier answer read the string as a synonym (`match` with `synonym`), the later one as no synonym
  at an earlier release than the target (a former name before a present synonym);
- `read_by_form`: the earlier answer found nothing, the later one read the string by its form (`match` with `isoform`,
  `isoform_entry` or `embedded`);
- `kept_id_note`: the later answer carries the note on an id kept while its gene's content moved
  (`id_kept_content_moved`);
- `other`: anything else, listed with both answers.
"""
import argparse
import csv
import gzip
import json
from collections import Counter

csv.field_size_limit(1 << 30)


# The words of a result's `match` that say the string was read by its form: an isoform accession the graph holds as
# its own record (`isoform`), an isoform accession read as its entry (`isoform_entry`), an identifier within a longer
# string (`embedded`).
FORM_MATCHES = ("isoform", "isoform_entry", "embedded")


def by_form(match):
    """Whether an answer's `match` (its words joined by `:`) says the string was read by its form."""
    return any(word in FORM_MATCHES for word in str(match or "").split(":"))


def classify(row, res):
    q = json.loads(row["query"]) if row.get("query") else {}
    ma, mb = str(row.get("match_a") or ""), str(row.get("match_b") or "")
    if q.get("from_release") not in (None, ""):
        return "given_release_by_form" if by_form(mb) else "given_release"
    if ("copy" in ma) != ("copy" in mb):
        return "batch_copy"
    notes = set(res.note_codes()) if res is not None else set()
    same = (row["got_a"] or "") == (row["got_b"] or "")
    if same and res is not None and res.other_readings:
        return "other_readings_added"
    read_at = getattr(res, "read_at", None) if res is not None else None
    read_at = getattr(read_at, "last", read_at)  # a range read: its last release
    if "synonym" in ma and "synonym" not in mb and read_at is not None and q.get("to_release") \
            and int(read_at) < int(q["to_release"]):
        return "former_name"
    if row["status_a"] in ("not_found", "unresolved", "unknown_version") and by_form(mb):
        return "read_by_form"
    if "id_kept_content_moved" in notes:
        return "kept_id_note"
    return "other"


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--moves", required=True)
    ap.add_argument("--organism", required=True)
    ap.add_argument("--graph", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    from idtrack import API

    from idtrack_reproducibility import words as W

    api = API.load(a.graph)
    of = W.interface_of(api)
    target = api.graph.snapshot_release
    rows, counts = [], Counter()
    with gzip.open(a.moves, "rt", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["organism"] != a.organism:
                continue
            q = json.loads(r["query"]) if r.get("query") else {}
            res = None
            ident = q.get("id")
            if ident:
                kw = W.arguments(dict(from_release=q.get("from_release"), to_release=q.get("to_release"),
                                      final_database=q.get("final_database"), explain=True), of)
                try:
                    res = api.convert(str(ident), **kw)
                except Exception:  # noqa: BLE001  (an error is an answer: classed as `other`)
                    res = None
            cls = classify(r, res)
            counts[(r["part"], r["view"], cls)] += 1
            rows.append(dict(r, rule=cls, notes=",".join(res.note_codes()) if res is not None else "",
                             read_at="" if res is None or getattr(res, "read_at", None) is None else str(res.read_at),
                             other_readings=len(res.other_readings) if res is not None else ""))
    keys = list(rows[0]) if rows else ["organism"]
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, delimiter="\t", lineterminator="\n", restval="")
        w.writeheader()
        w.writerows(rows)
    for (part, view, cls), n in sorted(counts.items()):
        print(a.organism, part, view, cls, n, sep="\t")


if __name__ == "__main__":
    main()
