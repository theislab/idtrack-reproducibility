"""The group's table, recomputed.tsv: the 73 keys of the group, one row each (key, stated, recomputed, agrees,
how recomputed, script), merged from the three tables of its scripts and sorted by key.

  - out/recomputed_tools.tsv (tools_rows.py): the 25 keys of the experiment `tools`;
  - part_contests/recomputed_part.tsv (contests/write_tsv.py): the 26 keys of the experiment `contests`;
  - part_connected_authority/recomputed_part.tsv (connected_authority/assemble.py): the 22 keys of the experiments
    `connected` and `authority_record`.

Each table names its scripts relative to its own folder (`code/<script>`); here they are named by their place in this
repository: `recomputation/tools/<script>`, `recomputation/tools/contests/<script>` and
`recomputation/tools/connected_authority/<script>`. A row that names no script ("none (read)") keeps its words.

Usage: python build_recomputed.py   (in the group's output folder; run.py's last step)

Reads the three tables above in the output folder (common.out_folder("tools")); nothing of the data root.
Writes recomputed.tsv in the output folder, which run.py compares with recomputation/records/tools.tsv.
"""
import csv

from common import out_folder

OUT = out_folder("tools")
TABLES = (("out/recomputed_tools.tsv", "recomputation/tools/"),
          ("part_contests/recomputed_part.tsv", "recomputation/tools/contests/"),
          ("part_connected_authority/recomputed_part.tsv", "recomputation/tools/connected_authority/"))
HEADER = ["key", "stated", "recomputed", "agrees", "how recomputed", "script"]

rows = []
for name, place in TABLES:
    with open(OUT / name, encoding="utf-8", newline="") as fh:
        table = list(csv.reader(fh, delimiter="\t"))
    assert [c.replace("how recomputed", "how") for c in table[0]] == [c.replace("how recomputed", "how") for c in HEADER], table[0]
    for r in table[1:]:
        r = list(r)
        r[5] = "; ".join(place + s[len("code/"):] if s.startswith("code/") else s for s in r[5].split("; "))
        rows.append(r)
keys = [r[0] for r in rows]
assert len(keys) == len(set(keys)), "a key in two tables"
rows.sort(key=lambda r: r[0])
with open(OUT / "recomputed.tsv", "w", encoding="utf-8", newline="") as fh:
    w = csv.writer(fh, delimiter="\t", lineterminator="\n")
    w.writerow(HEADER)
    w.writerows(rows)
print(len(rows), "keys;", sum(r[3] == "yes" for r in rows), "agree")
