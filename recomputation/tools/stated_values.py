"""The stated values of the group's 73 keys, as one table that the later steps read: key, plain (the printed text), raw
(the number or list behind it, as JSON) and note, from the values the repository's reader printed.

The group's keys are those of its four experiments: `tools` (`tools.*`, `table1.retired_ids.*`, `fig4.readings.*`),
`connected` and `authority_record` (`connected.*`, `authority_record.*`, `table1.ncbi.*`, `table1.protein.*`,
`table1.symbols.*`) and `contests` (`contests.*`, `fig4.situations.*`).

Usage: python stated_values.py {values}   (in the group's output folder; run.py's first step)

Reads the stated values' JSON (`idtrack-repro paper values`; common.stated_values, or the file given); nothing of the
data root. Writes out/stated_values.tsv in the output folder (common.out_folder("tools")), sorted by key.
"""
import json
import sys
from pathlib import Path

import pandas as pd

from common import out_folder, stated_values

PREFIXES = ("tools.", "table1.retired_ids.", "fig4.readings.", "connected.", "authority_record.", "table1.ncbi.",
            "table1.protein.", "table1.symbols.", "contests.", "fig4.situations.")

OUT = out_folder("tools") / "out"
OUT.mkdir(parents=True, exist_ok=True)
v = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8")) if len(sys.argv) > 1 else stated_values(out_folder("tools"))
rows = [(k, e.get("plain"), json.dumps(e.get("raw")), e.get("note")) for k, e in sorted(v.items()) if k.startswith(PREFIXES)]
out = pd.DataFrame(rows, columns=["key", "plain", "raw", "note"])
out.to_csv(OUT / "stated_values.tsv", sep="\t", index=False)
print(len(out), "keys")
