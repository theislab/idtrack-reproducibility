"""Read the gene tables (`var`) of the portal's long-term data releases (the Census) into the store.

    <exp_vocabularies python> -m idtrack_reproducibility.experiments.vocabularies.census --data <data root>

The roster's rows `census_lts_<date>` name a TileDB-SOMA array on the portal's public bucket. It is read anonymously
with TileDB-SOMA (environment `environments/exp_vocabularies.yml`), and its columns `soma_joinid`, `feature_id`,
`feature_name` are written as fetched to `raw/<list_id>/var.tsv`, with a row in the store's index (the array's
address, the time, the bytes and sha256 of the table written; the array's own fragments are not kept, so a later
reading of the same address is compared with this table by its sha256). A reading that fails (no HTTP status: a
passing failure, `experiments/failure.py`) is recorded with a row `error`, asked again by the next run, and ends the
step with a non-zero exit naming each, after the other builds were read: `lists` needs every build.
"""
import argparse
import os

from idtrack_reproducibility.experiments.vocabularies import fetch as F
from idtrack_reproducibility.experiments.vocabularies import roster


def main(argv=None):
    import tiledbsoma

    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--data", required=True)
    a = ap.parse_args(argv)
    store = F.Store(a.data)
    failed = []
    ctx = tiledbsoma.SOMATileDBContext(tiledb_config={"vfs.s3.no_sign_request": "true", "vfs.s3.region": "us-west-2"})
    for row in roster.read():
        lid = row["list_id"]
        if not lid.startswith("census_lts_") or store.done(lid):
            continue
        if store.held(lid, "var.tsv"):  # read before, its row not written: recorded from its bytes, not read again
            store.recover(lid, "var.tsv", row["address"], "200", "tiledbsoma DataFrame.read")
            continue
        t = F.now()
        try:
            with tiledbsoma.DataFrame.open(row["address"], context=ctx) as var:
                df = var.read(column_names=["soma_joinid", "feature_id", "feature_name"]).concat().to_pandas()
        except Exception as e:  # kept as a failed reading
            store.add(list_id=lid, address=row["address"], asked="tiledbsoma DataFrame.read", time=t, status="error",
                      note=repr(e)[:300])
            print(lid, "error", e, flush=True)
            failed.append(f"{lid}: {e!r}"[:300])
            continue
        dest = store.put(lid, "var.tsv", [df.to_csv(sep="\t", index=False).encode()])
        store.add(list_id=lid, address=row["address"], asked="tiledbsoma DataFrame.read soma_joinid,feature_id,feature_name",
                  time=t, bytes=os.path.getsize(dest), sha256=F.sha256_of(dest), status="200",
                  file=os.path.basename(dest),
                  note=f"tiledbsoma {tiledbsoma.__version__}; {len(df)} rows")
        print(lid, len(df), flush=True)
    if failed:
        raise SystemExit(f"vocabularies: could not read {failed}; the failed readings are recorded in the store's "
                         "index: submit the step again")


if __name__ == "__main__":
    main()
