"""The part's table, recomputed_part.tsv: the 26 keys of the experiment `contests`, stated beside recomputed, with the
verdict of each situation at the bar 0.90 (holds, fails, short of the bar; no conclusion under 30 judged units).

Usage: python write_tsv.py   (in the group's output folder; run.py's step, after recompute.py and stated_values.py)

Reads, in the output folder (common.out_folder("tools")): out/stated_values.tsv (stated_values.py),
part_contests/out/cells.tsv and part_contests/out/keys_shared.tsv (recompute.py); nothing of the data root.
Writes part_contests/recomputed_part.tsv (key, stated, recomputed, agrees, how, script), which build_recomputed.py
merges into the group's table.
"""
import csv, os

from common import out_folder

HERE = str(out_folder("tools") / "part_contests")
stated = {r["key"]: r for r in csv.DictReader(open(os.path.join(os.path.dirname(HERE), "out", "stated_values.tsv")), delimiter="\t")}
cells = {(r["contest"], r["relation"], r["half"]): r for r in csv.DictReader(open(os.path.join(HERE, "out", "cells.tsv")), delimiter="\t")}
keys = {(r["relation"], r["half"]): r for r in csv.DictReader(open(os.path.join(HERE, "out", "keys_shared.tsv")), delimiter="\t")}
SIT = dict(split="content_as_separator", content="content_where_record_silent", moved="first_exception", ends="identical_place")
def verdict(lo, hi, units, line=0.90):
    if units < 30 or lo == "" or hi == "":
        return "no conclusion"
    if float(lo) >= line:
        return "holds at the bar"
    if float(hi) < line:
        return "fails at the bar"
    return "short of the bar"
out = []
def add(key, rec, agrees, how, script):
    out.append(dict(key=key, stated=f"{stated[key]['plain']} | {stated[key]['raw']}", recomputed=rec, agrees=agrees, how=how, script=script))
add("contests.bar", "0.90", "yes", "read CONTEST_BAR in paper/design.py line 66", "none (read)")
k = keys[("chain", "open")]
for col in ("judged", "keys_right", "keys_another_gene", "shared_right", "shared_another_gene"):
    key = f"contests.keys_against_shared_identifiers.{col}"
    mine = float(k[col]); theirs = float(stated[key]["raw"])
    add(key, k[col], "yes" if abs(mine - theirs) < 0.005 else "no", "reference rows (retired, record and content silent, chain, open by lineage hash), sequence truth one gene, keys and IDTrack 0.2.0's stored answers with a shared-identifier step, 1/k rule", "code/recompute.py")
for sit, contest in SIT.items():
    for rel in ("chain", "none", "same"):
        s, b = cells[(contest, rel, "sealed")], cells[(contest, rel, "both")]
        key = f"fig4.situations.{sit}.{rel}"
        if key not in stated:
            continue
        rec = [float(s["share"]) if s["share"] != "" else None, float(s["wilson_low"]) if s["wilson_low"] != "" else None, float(s["wilson_high"]) if s["wilson_high"] != "" else None,
               int(s["judged_units"]), int(s["right"]), int(s["judged"]), int(b["right"]), int(b["judged"])]
        import json
        theirs = json.loads(stated[key]["raw"])
        same = all((a is None and c is None) or (a is not None and c is not None and abs(a - c) < 0.00006) for a, c in zip(rec, theirs))
        extra = f"; own bootstrap over the fold's units, two seeds: {s['unit_boot_low']}-{s['unit_boot_high']} and {s['unit_boot2_low']}-{s['unit_boot2_high']}" if s["share"] != "" else ""
        add(key, json.dumps(rec) + extra, "yes" if same else "no", "classes from the reference's statements, truth from its own file, fold from the salt, seen list, Wilson over judged lines (the stated columns); sealed and both", "code/recompute.py")
        v = verdict(s["wilson_low"], s["wilson_high"], int(s["judged_units"]))
        add(key + ".verdict", v, "yes" if v == stated[key + ".verdict"]["plain"] else "no", "bar 0.90 on the recomputed interval and judged units of the sealed half (holds, fails, short, under 30 units no conclusion)", "code/write_tsv.py")
out.sort(key=lambda r: r["key"])
with open(os.path.join(HERE, "recomputed_part.tsv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["key", "stated", "recomputed", "agrees", "how", "script"], delimiter="\t", lineterminator="\n")
    w.writeheader(); w.writerows(out)
from collections import Counter
print(len(out), Counter(r["agrees"] for r in out))
for r in out:
    print(r["key"], "|", r["stated"][:70], "|", r["recomputed"][:110], "|", r["agrees"])
