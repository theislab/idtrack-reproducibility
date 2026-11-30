"""The input of the task `pqtl`, once, into `raw/pqtl/`: the study's supplementary tables (a workbook).

    python -m idtrack_reproducibility.experiments.crossmodal.pqtl.fetch
"""
from idtrack_reproducibility.experiments.crossmodal import store

TASK = "pqtl"
WORKBOOK = ("https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-018-0175-2/MediaObjects/"
            "41586_2018_175_MOESM4_ESM.xlsx")
PATH = "papers/sun2018_supplementary_tables.xlsx"


def main(argv=None):
    print(store.fetch(TASK, WORKBOOK, PATH))


if __name__ == "__main__":
    main()
