"""Compare the stated values of the sequence/organisms keys with out/seqsum_seed<seed>.tsv: one line per key (key, the
stated plain text, the stated raw value, this script's value, how it was computed).

Usage: python compare_seq.py [<seed> ...]   (the first seed names the summary read; 7 by default)

Reads the stated values (the repository's reader's values.json, common.stated_values) and out/seqsum_seed<seed>.tsv
(written by seqsum.py) in the output folder.
Prints the lines and writes them to out/compare_seq_seed<seed>.tsv in the output folder.
"""
import json
import sys

import pandas as pd

from common import out_folder, stated_values

F = out_folder("record")
seeds = sys.argv[1:] or ["7"]
st = stated_values(F)
sums = {s: pd.read_csv(f"{F}/out/seqsum_seed{s}.tsv", sep="\t").set_index(["organism", "half"]) for s in seeds}
W = {"human": "homo_sapiens", "mouse": "mus_musculus", "pig": "sus_scrofa", "rhesus": "macaca_mulatta",
     "cynomolgus": "macaca_fascicularis"}


def row(org, half, s=None):
    return sums[s or seeds[0]].loc[(org, half)]


out = []


def put(key, mine, how):
    raw = st[key]["raw"]
    out.append((key, st[key]["plain"], raw, mine, how))


for w, o in W.items():
    s, b = row(o, "sealed"), row(o, "both")
    put(f"sequence.inferred_right_{w}_share",
        [s.inf_exact_share, s.inf_exact_lo, s.inf_exact_hi, s.inf_units, s.inf_exact, s.answers_inferred,
         b.inf_exact, b.answers_inferred], "precision, exact of inferred answers")
    put(f"sequence.inferred_answers_{w}_share",
        [s.reach_share, s.reach_lo, s.reach_hi, s.reach_units, s.ends_exact, s.one_gene, b.ends_exact, b.one_gene],
        "ends, exact of one-gene lines")
    put(f"sequence.inferred_another_gene_{w}_share",
        [s.ends_other_share, s.ends_other_lo, s.ends_other_hi, s.ends_other_units, s.ends_other_gene, s.one_gene,
         b.ends_other_gene, b.one_gene], "ends, another gene of one-gene lines")
    put(f"sequence.inferred_no_gene_{w}_share",
        [s.silent_share, s.silent_lo, s.silent_hi, s.silent_units, s.silent, s.silent_of, b.silent, b.silent_of],
        "silent where the sequence names no gene")
for w in ("human", "mouse"):
    o = W[w]
    s, b = row(o, "sealed"), row(o, "both")
    put(f"sequence.place_idtrack_{w}_share",
        [s.chain_idtrack_share, s.chain_idtrack_lo, s.chain_idtrack_hi, s.chain_idtrack_units, s.chain_idtrack_k,
         s.chain_idtrack_of, b.chain_idtrack_k, b.chain_idtrack_of], "chain lines, IDTrack exact")
    put(f"sequence.place_right_{w}_share",
        [s.chain_place_share, s.chain_place_lo, s.chain_place_hi, s.chain_place_units, s.chain_place_k,
         s.chain_place_of, b.chain_place_k, b.chain_place_of], "chain lines, place exact")
for o in ["rattus_norvegicus", "callithrix_jacchus", "pan_troglodytes", "gorilla_gorilla", "oryctolagus_cuniculus",
          "microcebus_murinus", "danio_rerio"]:
    b = row(o, "both")
    put(f"organisms.{o}.primary_share", [b.inf_exact_share, b.inf_exact_lo, b.inf_exact_hi, b.inf_units, b.inf_exact,
                                         b.answers_inferred, b.inf_exact, b.answers_inferred], "precision exact")
    put(f"organisms.{o}.another_gene_share",
        [b.inf_other_gene_share, b.inf_other_gene_lo, b.inf_other_gene_hi, b.inf_units, b.inf_other_gene,
         b.answers_inferred, b.inf_other_gene, b.answers_inferred], "precision another gene")
    put(f"organisms.{o}.part_share", [b.inf_part_share, b.inf_part_lo, b.inf_part_hi, b.inf_units, b.inf_part,
                                      b.answers_inferred, b.inf_part, b.answers_inferred], "precision part")
    put(f"organisms.{o}.reach", [b.reach_share, b.reach_lo, b.reach_hi, b.reach_units, b.ends_exact, b.one_gene,
                                 b.ends_exact, b.one_gene], "ends exact of one-gene lines")
    put(f"organisms.{o}.gate0", b.record_none, "record_none, both tiers")
for k, mine, how in (("sequence.ends_one_gene_human_ids", row("homo_sapiens", "both").one_gene, "count"),
                     ("sequence.record_names_gene_tier_human_ids", row("homo_sapiens", "both").record_gene, "count"),
                     ("sequence.record_names_human_retired", row("homo_sapiens", "both").retired_primary, "count")):
    put(k, mine, how)
for w, o in W.items():
    b = row(o, "both")
    put(f"sequence.ends_one_gene_{w}_share", b.one_gene / b.record_none, "one_gene / record_none")
for w in ("human", "mouse"):
    b = row(W[w], "both")
    put(f"sequence.ends_{w}_share", b.record_none / b.retired_primary, "record_none / retired_primary")
b = row("homo_sapiens", "both")
put("sequence.record_names_gene_tier_human_share", b.record_gene / b.retired_primary, "record_gene / retired")
rng = [row(o, "both").record_gene / row(o, "both").retired_primary for o in W.values()]
put("sequence.record_names_gene_tier_range_share", [min(rng), max(rng)], "range over five")
rng = [row(o, "both").record_none / row(o, "both").retired_primary for o in W.values()]
put("sequence.ends_in_ten_word", [min(rng), max(rng)], "range over five")
put("sequence.record_names_in_ten_word", [min(rng), max(rng)], "range over five (complement printed)")
s = row("homo_sapiens", "sealed")

lines = []
for key, plain, raw, mine, how in out:
    def f(x):
        return [round(float(v), 4) for v in x] if isinstance(x, list) else round(float(x), 6)
    lines.append(f"{key}\t{plain}\t{json.dumps(raw)}\t{json.dumps(f(mine))}\t{how}")
    print(lines[-1])
with open(f"{F}/out/compare_seq_seed{seeds[0]}.tsv", "w", encoding="utf-8") as fh:
    fh.write("".join(x + "\n" for x in lines))
