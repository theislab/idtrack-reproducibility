"""The guide libraries of the task `guides`, read from the store into one table per library: guide, label (the gene id
where the library carries one, else the symbol), symbol, gene id, RefSeq transcript, spacer sequence.

Non-targeting and control guides (no gene label) are left out. The libraries' dates are those of their design
(`DATES`; the dependency map's guide table is of its release).
"""
import io
import re

import pandas as pd

from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store as S
from idtrack_reproducibility.experiments.crossmodal.guides import fetch as F

TASK = "guides"
ORGANISM = {"geckov2_human": "homo_sapiens", "brunello": "homo_sapiens", "avana": "homo_sapiens",
            "geckov2_mouse": "mus_musculus", "brie": "mus_musculus"}
DATES = {"geckov2_human": "2014", "geckov2_mouse": "2014", "brunello": "2016", "brie": "2016", "avana": "2024"}
COLUMNS = ["guide", "label", "symbol", "gene_id", "refseq", "sequence"]


def _read(path):
    txt = open(path, "rb").read().decode("utf-8", errors="replace").replace("\r\n", "\n").replace("\r", "\n")
    return pd.read_csv(io.StringIO(txt), sep="\t" if path.endswith(".txt") else ",", dtype=str,
                       keep_default_na=False)


def read(lib):
    if lib == "avana":
        d = _read(C.other_store(*F.AVANA[:1], "raw", F.AVANA[1]))
        d = d[d["Gene"] != ""]
        m = d["Gene"].str.extract(r"^(.*) \((\d+)\)$")
        out = pd.DataFrame({"guide": d["sgRNA"] + "#" + d["Gene"], "symbol": m[0].fillna(d["Gene"]),
                            "gene_id": m[1].fillna(""), "refseq": "", "sequence": d["sgRNA"]})
    elif lib in ("brunello", "brie"):
        d = pd.concat([_read(S.stored(TASK, p)) for p in F.library_files(lib)], ignore_index=True)
        d = d[(d["Target Gene ID"] != "") & ~d["Target Gene Symbol"].str.startswith("Non-Targeting")]
        out = pd.DataFrame({"guide": [f"{lib}_{i}" for i in d.index], "symbol": d["Target Gene Symbol"],
                            "gene_id": d["Target Gene ID"].str.replace(r"\.0$", "", regex=True),
                            "refseq": d["Target Transcript"], "sequence": d["sgRNA Target Sequence"]})
    else:
        d = pd.concat([_read(S.stored(TASK, p)) for p in F.library_files(lib)], ignore_index=True)
        d = d[(d["gene_id"] != "") & ~d["gene_id"].str.match(r"(?i)non.?targeting")]
        out = pd.DataFrame({"guide": d["UID"], "symbol": d["gene_id"], "gene_id": "", "refseq": "",
                            "sequence": d["seq"]})
    out["label"] = [g if g else s for g, s in zip(out["gene_id"], out["symbol"])]
    out["sequence"] = [re.sub(r"[^ACGT]", "", s.upper()) for s in out["sequence"]]
    return out[COLUMNS].reset_index(drop=True)
