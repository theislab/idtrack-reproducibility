"""The aligner: minimap2, splice-aware, run on the stored genome and the selected transcripts.

`index` writes the genome's minimap2 index (`derived/<organism>/genome/<assembly>.splice_hq.mmi`, rebuildable);
its measurement beside it (`.mmi.json`); `run` aligns a FASTA of transcripts to it and writes PAF with CIGAR (`-c`). The aligner is the one beside the
running Python (the environment `exp_sequence.yml`), else the one on the path; its version is recorded.
"""
import json
import os
import resource
import shutil
import subprocess
import sys
import time

from idtrack_reproducibility.experiments.sequence import store as S


def binary():
    here = os.path.join(os.path.dirname(sys.executable), "minimap2")
    if os.path.exists(here):
        return here
    found = shutil.which("minimap2")
    if not found:
        raise SystemExit("minimap2 not found: run in the environment of environments/exp_sequence.yml")
    return found


def version():
    return subprocess.run([binary(), "--version"], capture_output=True, text=True, check=True).stdout.strip()


def index_path(org, assembly, preset):
    return os.path.join(S.root(), "derived", org, "genome", f"{assembly}.{preset.replace(':', '_')}.mmi")


def _measure(cmd, stdout=None):
    t0 = time.time()
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    subprocess.run(cmd, check=True, stdout=stdout)
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    return dict(seconds=round(time.time() - t0, 1), cpu_seconds=round((after.ru_utime + after.ru_stime)
                - (before.ru_utime + before.ru_stime), 1), peak_rss_kb=after.ru_maxrss)


def index(org, assembly, genome, th, threads):
    """Build the index once; returns (path, measurement or None where it existed)."""
    out = index_path(org, assembly, th["aligner"]["preset"])
    rec = out + ".json"
    if os.path.exists(out):
        return out, (json.load(open(rec)) if os.path.exists(rec) else None)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    m = _measure([binary(), "-x", th["aligner"]["preset"], "-t", str(threads), "-d", out + ".tmp", genome])
    m.update(threads=threads, genome=os.path.basename(genome), minimap2=version())
    os.replace(out + ".tmp", out)
    with open(rec, "w") as fo:
        json.dump(m, fo, indent=1)
    return out, m


def run(mmi, queries, paf, th, threads):
    """Align the transcripts of `queries` (FASTA) to the indexed genome; returns the measurement."""
    a = th["aligner"]
    cmd = [binary(), "-t", str(threads), "-c", "-x", a["preset"], "-uf", "--secondary=yes",
           "-N", str(a["secondary_max"]), "-p", str(a["secondary_ratio"]), "-s", str(a["min_dp_score"]),
           "-m", str(a["min_chain_score"]), "-n", str(a["min_minimizers"]), mmi, queries]
    with open(paf + ".tmp", "w") as fo:
        m = _measure(cmd, stdout=fo)
    os.replace(paf + ".tmp", paf)
    m["command"] = " ".join(os.path.basename(c) if c in (mmi, queries, cmd[0]) else c for c in cmd)
    return m
