"""The manifest of what the experiment read from outside: `sources.tsv` beside this module, made from the store's index.

    python -m idtrack_reproducibility.experiments.uc_models.manifest --data <data> [--shared <root>] [--check]

One row per file (`COLUMNS`): where it lies in the store (or in the vocabularies experiment's store, `held_by`), its
address, what was asked, the date, the bytes, the sha256, and whether it can be fetched again byte for byte
(`again`): `exact` for a file a server keeps as it is (a release of a model, a deposit's file, a vendor's archive),
`moving` for an address whose file its maker may replace (a repository's main branch), `stored` for an answer of a
service that counts or searches (downloads, articles), which only the stored response gives again. Failed responses are
listed with their status. `--check` compares the manifest with the store and exits non-zero on a difference.
"""
import argparse
import csv
import os
import sys

from idtrack_reproducibility.experiments.uc_models import layout as LY
from idtrack_reproducibility.experiments.uc_models import sources as S
from idtrack_reproducibility.experiments.uc_models import store as ST

COLUMNS = ["path", "held_by", "url", "asked", "date", "status", "bytes", "sha256", "again"]
HERE = os.path.dirname(__file__)


def again(url):
    if any(h in url for h in ("pypistats.org", "europepmc", "huggingface.co/api/")):
        return "stored"
    if "/main/" in url or "/master/" in url:
        return "moving"
    return "exact"


def rows(L):
    s = ST.Store(L.raw())
    last = {}
    for r in s.rows():
        if r["status"] in ST.DONE or r["path"] not in last:
            last[r["path"]] = r
    out = []
    for p, r in sorted(last.items()):
        out.append(dict(path=p, held_by="", url=r["url"], asked=r["asked"], date=r["fetched_at"], status=r["status"],
                        bytes=r["bytes"], sha256=r["sha256"], again=again(r["url"])))
    for url, (lid, name) in sorted(S.VOCAB_HELD.items()):
        f = L.vocab("raw", lid, name)
        if os.path.exists(f):
            out.append(dict(path=f"{lid}/{name}", held_by="vocabularies", url=url, asked=url, date="", status="held",
                            bytes=os.path.getsize(f), sha256=ST.sha256(f), again=again(url)))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    LY.add_arguments(ap)
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args(argv)
    L = LY.from_args(a)
    new = rows(L)
    path = os.path.join(HERE, "sources.tsv")
    if a.check:
        with open(path) as fh:
            old = list(csv.DictReader(fh, delimiter="\t"))
        key = lambda r: (r["path"], r["sha256"], str(r["bytes"]))  # noqa: E731
        diff = {key(r) for r in old} ^ {key(r) for r in new}
        print(f"{len(diff)} differences")
        sys.exit(1 if diff else 0)
    with open(path, "w") as fh:
        w = csv.DictWriter(fh, COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(new)
    print(path, len(new))


if __name__ == "__main__":
    main()
