"""The two published release guessers, run on the census's lists beside the dating by overlap and IDTrack's
(docs/experiments/survey.md, "Other guessers").

Usage (in the environment `environments/survey_guessers.yml`, with this package on the path):

    python -m idtrack_reproducibility.experiments.survey.guessers run [--shard i/n] [--organisms ...]

- **genevintage** (R, CRAN 0.1.3): `detect_release(ids)` on a list's ids, as its documentation shows; its first row is
  its answer (species, source `ensembl` or `gencode`, release), and its rows within the same distance as the first
  are kept as its tie.
- **cbGenes guess** (UCSC Cell Browser 1.2.22): `cbGenes guess <file> <organism>` on a file of the list's ids, and
  apart on a file of its symbols, as its usage line says; its answer is the line `Best <organism> Gencode release`
  (human and mouse only); a list on which it gives no answer, or that outlasts its time limit, has its error
  recorded. Its signature files are downloaded by the tool itself into `$CBDATA`
  (`<experiments>/survey/raw/_tools/cellbrowserData/`), kept there; the tool runs through `cbgenes`, which writes those
  downloads as `idtrack_reproducibility.rawfile` says (never into a file that is there).

A GENCODE release is read as the Ensembl release GENCODE's table gives (`stated.GENCODE`). One row per distinct content
and organism to `records/census/guessers.jsonl` (appended; a content there is done).
"""
import argparse
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile

from idtrack_reproducibility.experiments.survey import cbgenes as CB
from idtrack_reproducibility.experiments.survey import census as CE
from idtrack_reproducibility.experiments.survey import stated as ST
from idtrack_reproducibility.experiments.survey import store as S

CB_ORG = {"homo_sapiens": "human", "mus_musculus": "mouse"}
BATCH = 40
GV_SCRIPT = r"""
suppressMessages(library(genevintage))
args <- commandArgs(trailingOnly = TRUE)
out <- list()
for (p in readLines(args[1])) {
  ids <- readLines(p)
  r <- tryCatch(as.data.frame(detect_release(ids)), error = function(e) conditionMessage(e))
  if (is.character(r)) { out[[p]] <- list(error = r); next }
  top <- r[r$dist <= r$dist[1] + 1e-9, ]
  out[[p]] <- list(species = top$species, source = top$source, release = top$release, dist = top$dist,
                   first = as.list(r[1, c("species", "source", "release", "dist")]))
}
writeLines(jsonlite::toJSON(out, auto_unbox = TRUE), args[2])
"""


def to_ensembl(organism, source, release):
    if source == "ensembl":
        return int(release)
    key = str(release).upper().replace("GENCODE-", "")
    if organism == "mus_musculus" and not key.startswith("M"):
        key = "M" + key
    return ST.GENCODE.get((organism, key))


CB_MEMORY = 3 * 1024 ** 3  # cbGenes reads a list it takes for NCBI Gene ids against a 164 MB table of all of them


def _limit():
    import resource
    resource.setrlimit(resource.RLIMIT_AS, (CB_MEMORY, CB_MEMORY))


CB_SECONDS = 600  # the most one list is given; a list that outlasts it is that list's error


def cb_guess(path, organism):
    """cbGenes' answer on one list ({gencode, ensembl}), or {error}: the tool's own message where it gives no answer,
    or the time limit (`CB_SECONDS`) where it outlasts it; an error is that list's row, never the step's end. A run
    that a failure of this file system ended (`cbgenes.LOCAL_WRITE_EXIT`) is no answer: it ends the step."""
    try:
        r = subprocess.run([sys.executable, "-m", "idtrack_reproducibility.experiments.survey.cbgenes", "guess", path,
                            CB_ORG[organism]], capture_output=True, text=True, timeout=CB_SECONDS, preexec_fn=_limit)
    except subprocess.TimeoutExpired:
        return dict(error=f"TimeoutExpired: no answer within {CB_SECONDS} s")
    if r.returncode == CB.LOCAL_WRITE_EXIT:
        raise SystemExit(f"cbGenes on {path}: {r.stderr.strip()[-300:]}")
    m = re.search(r"Best \S+ Gencode release\s+gencode-(\S+)", r.stdout)
    if not m:
        return dict(error=(r.stderr or r.stdout)[-300:])
    return dict(gencode=m.group(1), ensembl=to_ensembl(organism, "gencode", m.group(1)))


def run(shard=None, organisms=None, log=print):
    # done: a content whose genevintage answer (or error) is recorded; a row without it (a run cut short) is asked again
    done = {(r["content"], r["organism"]) for r in CE.read_rows(CE.rec("guessers.jsonl")) if "genevintage" in r}
    todo = {}
    for r in CE.read_rows(CE.rec("readings.jsonl")):
        org, sha = r.get("organism"), r.get("content_file")
        if org not in ("homo_sapiens", "mus_musculus", "sus_scrofa", "macaca_mulatta", "macaca_fascicularis"):
            continue
        if organisms and org not in organisms or (sha, org) in done:
            continue
        if shard and int(sha[:8], 16) % shard[1] != shard[0]:
            continue
        todo[(sha, org)] = r
    with tempfile.TemporaryDirectory() as tmp:
        files = {}
        for (sha, org) in todo:
            doc = CE.get_content(sha)
            for kind in ("ids", "symbols"):
                vals = doc.get(kind) or []
                if vals:
                    p = os.path.join(tmp, f"{sha}.{kind}.txt")
                    with open(p, "w") as fh:
                        fh.write("\n".join(vals) + "\n")
                    files[(sha, org, kind)] = p
        # genevintage on the lists' ids, BATCH lists to one R process (a process's memory grows with the lists it read)
        gv = {}
        idfiles = [p for (sha, org, kind), p in files.items() if kind == "ids"]
        script = os.path.join(tmp, "gv.R")
        with open(script, "w") as fh:
            fh.write(GV_SCRIPT)
        for j in range(0, len(idfiles), BATCH):
            lst = os.path.join(tmp, f"lists_{j}.txt")
            with open(lst, "w") as fh:
                fh.write("\n".join(idfiles[j:j + BATCH]) + "\n")
            outp = os.path.join(tmp, f"gv_{j}.json")
            subprocess.run(["Rscript", script, lst, outp], check=True, timeout=36000)
            with open(outp) as fh:
                gv.update(json.load(fh))
        for (sha, org) in todo:
            row = dict(content=sha, organism=org)
            p = files.get((sha, org, "ids"))
            g = gv.get(p) if p else dict(error="no ids")
            if g:
                if "error" in g:
                    row["genevintage"] = dict(error=g["error"])
                else:
                    rel = [to_ensembl(org, s, r) for s, r in zip(_list(g["source"]), _list(g["release"]))]
                    row["genevintage"] = dict(first=g["first"], tie_ensembl=sorted({r for r in rel if r}),
                                              ensembl=to_ensembl(org, g["first"]["source"], g["first"]["release"]))
            if org in CB_ORG:
                for kind in ("ids", "symbols"):
                    p = files.get((sha, org, kind))
                    if p:
                        row[f"cbgenes_{kind}"] = cb_guess(p, org)
            CE.append(CE.rec("guessers.jsonl"), row)
            log(sha[:12], org, (row.get("genevintage") or {}).get("ensembl"), (row.get("cbgenes_ids") or {}).get("ensembl"))
    return len(todo)


def _list(x):
    return x if isinstance(x, list) else [x]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("step", choices=["run"])
    ap.add_argument("--shard", default=None)
    ap.add_argument("--organisms", default=None)
    a = ap.parse_args(argv)
    os.environ.setdefault("CBDATA", os.path.join(S.raw_root(), "_tools", "cellbrowserData"))
    n = run(tuple(int(x) for x in a.shard.split("/")) if a.shard else None,
            set(a.organisms.split(",")) if a.organisms else None, log=lambda *x: print(*x, flush=True))
    print(n, "contents guessed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
