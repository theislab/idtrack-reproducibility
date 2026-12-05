"""The sequence instrument: where an old gene's transcripts align on the genome of a target release, which genes of
that release their exonic bases cover, and the class of the answer.

Pure functions on parsed alignments and gene models; the steps that read and write files are in `pipeline.py`.

- **A transcript's alignment** (`parse_paf`, `blocks`): minimap2's PAF line with CIGAR; its exonic blocks on the genome
  are the stretches between introns (`N`), deletions included, 1-based inclusive. A transcript is aligned where its
  primary alignment reaches `min_identity` over `min_query_cover` of its length (`accepted`). A secondary alignment
  that scores at least `equal_score` of the primary and shares no base with it is an equal copy elsewhere.
- **A gene's evidence** (`gene_evidence`): the union of its aligned transcripts' primary blocks per sequence and strand
  (its aligned exonic bases), the exon bases each gene of the target shares with them on the strand (`hits`), the
  class (`classify`), the genes that hold equal copies, and, as the stricter tier, the genes of the target with a
  transcript of identical sequence (by checksum). A multi-copy gene (at least `multicopy_share` of its aligned
  transcripts have an equal copy) whose copies lie in more than one gene of the target is of class `copies`: no gene
  is named, since which copy the aligner made primary is no evidence.
- **The classes** (`classify`, the rules of family D's place with the thresholds file's values): `one` (the only
  gene held, with at least `min_share` of the aligned bases), `dominant` (several held, one told by shares or by
  mutual shares), `below_share` (one gene held, with less), `several`, `none` (aligned, no gene there), and
  `unaligned` (no transcript aligned: the instrument abstains), `no_sequence` (the release's files hold no
  transcript of the gene).
"""
import collections
import hashlib
import os
import tomllib

HERE = os.path.dirname(os.path.abspath(__file__))
THRESHOLDS = os.path.join(HERE, "thresholds.toml")
NAMED = ("one", "dominant")


def threshold_file(name="primary"):
    """The thresholds file of a name: `primary` (`thresholds.toml`), or `thresholds_<name>.toml` beside it."""
    return THRESHOLDS if name == "primary" else os.path.join(HERE, f"thresholds_{name}.toml")


def thresholds(path=THRESHOLDS):
    """(thresholds dict, sha256 of the file)."""
    with open(path, "rb") as fh:
        raw = fh.read()
    return tomllib.loads(raw.decode()), hashlib.sha256(raw).hexdigest()


def parse_paf(line):
    """dict of one PAF line of minimap2 with `-c`."""
    f = line.rstrip("\n").split("\t")
    tags = {}
    for t in f[12:]:
        k, typ, v = t.split(":", 2)
        tags[k] = int(v) if typ == "i" else (float(v) if typ == "f" else v)
    return dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], t=f[5], tlen=int(f[6]),
                ts=int(f[7]), te=int(f[8]), match=int(f[9]), cols=int(f[10]), mapq=int(f[11]),
                primary=tags.get("tp", "P") == "P", score=tags.get("AS", tags.get("ms", 0)), cigar=tags.get("cg", ""))


def blocks(aln):
    """The exonic blocks of an alignment on the genome, 1-based inclusive, from its CIGAR (introns `N` split
    blocks; deletions belong to the block)."""
    out, t, start, num = [], aln["ts"], aln["ts"], ""
    for ch in aln["cigar"]:
        if ch.isdigit():
            num += ch
            continue
        n, num = int(num), ""
        if ch in "M=XD":
            t += n
        elif ch == "N":
            if t > start:
                out.append((start + 1, t))
            t += n
            start = t
    if t > start:
        out.append((start + 1, t))
    if not aln["cigar"]:
        out = [(aln["ts"] + 1, aln["te"])]
    return out


def identity(aln):
    return aln["match"] / aln["cols"] if aln["cols"] else 0.0


def query_cover(aln):
    return (aln["qe"] - aln["qs"]) / aln["qlen"] if aln["qlen"] else 0.0


def accepted(aln, th):
    a = th["alignment"]
    return identity(aln) >= a["min_identity"] and query_cover(aln) >= a["min_query_cover"]


def merge(iv):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def _overlap(a, b):
    """Bases shared by two lists of merged blocks."""
    n, i, j = 0, 0, 0
    while i < len(a) and j < len(b):
        lo, hi = max(a[i][0], b[j][0]), min(a[i][1], b[j][1])
        if lo <= hi:
            n += hi - lo + 1
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n


def transcript_alignment(alns, th):
    """The kept alignment of one transcript and its equal copies: (primary or None, [equal secondaries]).

    The primary is the best-scoring primary line (a split, chimeric alignment keeps its best piece); equal copies are
    the secondary lines that pass the acceptance thresholds, score at least `equal_score` of it and share no base
    with it."""
    prim = [a for a in alns if a["primary"]]
    if not prim:
        return None, []
    p = max(prim, key=lambda a: (a["score"], a["match"]))
    if not accepted(p, th):
        return None, []
    pb = merge(blocks(p))
    eq = []
    for a in alns:
        if a["primary"] or not accepted(a, th) or a["score"] < th["alignment"]["equal_score"] * p["score"]:
            continue
        if a["t"] == p["t"] and a["strand"] == p["strand"] and _overlap(merge(blocks(a)), pb):
            continue
        eq.append(a)
    return p, eq


def classify(hits, total, gene_bases, th):
    """(class, named genes) of the genes an old gene's aligned bases hold (family D's place's rules)."""
    g = th["gene"]
    hits = {k: v for k, v in hits.items() if v >= g["min_shared"]}
    if total <= 0:
        return "unaligned", []
    if not hits:
        return "none", []
    if len(hits) == 1:
        (t, b), = hits.items()
        return ("one", [t]) if b / total >= g["min_share"] else ("below_share", [])
    order = sorted(hits, key=lambda t: (-hits[t], t))
    first, second = hits[order[0]], hits[order[1]]
    by_bases = {order[0]} if (first / total >= g["min_share"] and second / total < g["min_share"]
                               and second < g["dominance"] * first) else set()
    mutual = [t for t, b in hits.items() if b / total >= g["min_share"] and gene_bases.get(t)
              and b / gene_bases[t] >= g["min_share"]]
    by_mutual = set(mutual) if len(mutual) == 1 and hits[mutual[0]] == first else set()
    chosen = by_bases | by_mutual
    if len(chosen) == 1:
        return "dominant", sorted(chosen)
    return "several", []


def gene_evidence(tx_alignments, target, th, target_sha=None, tx_sha=None):
    """The instrument's answer for one old gene.

    `tx_alignments`: {transcript: [parsed PAF lines]} of the gene's transcripts (a transcript with no line did not
    align); `target`: the target release's gene models (family D's place's `Models`); `target_sha`: {sha256: genes of the
    target with a transcript of that sequence}; `tx_sha`: {transcript: sha256}."""
    per_place = collections.defaultdict(list)
    idents, n_aligned, n_equal, equal_hits = [], 0, 0, collections.Counter()
    for tx, alns in tx_alignments.items():
        p, eq = transcript_alignment(alns, th)
        if p is None:
            continue
        n_aligned += 1
        idents.append(identity(p))
        per_place[(p["t"], p["strand"])].extend(blocks(p))
        if eq:
            n_equal += 1
            for a in [p] + eq:  # the gene each equal copy lies in, the primary's included
                h = target.overlaps(a["t"], a["strand"], merge(blocks(a)))
                if h:
                    equal_hits[max(h, key=lambda k: (h[k], k))] += 1
    hits, total, places = collections.Counter(), 0, []
    for (seq, strand), bl in per_place.items():
        m = merge(bl)
        total += sum(e - s + 1 for s, e in m)
        places.append(f"{seq}:{strand}:{m[0][0]}-{m[-1][1]}")
        hits.update(target.overlaps(seq, strand, m))
    gene_bases = {k: target.genes[k]["bases"] for k in hits if k in target.genes}
    cls, named = classify(dict(hits), total, gene_bases, th) if tx_alignments else ("no_sequence", [])
    identical = set()
    if target_sha and tx_sha:
        for tx in tx_alignments:
            identical |= set(target_sha.get(tx_sha.get(tx), ()))
    multicopy = n_aligned > 0 and n_equal / n_aligned >= th["gene"]["multicopy_share"]
    copies = sorted(equal_hits)
    if multicopy and len(copies) > 1 and cls in NAMED:
        # the sequence cannot tell the copies apart: which copy the aligner made primary is no evidence
        cls, named = "copies", []
    return dict(n_transcripts=len(tx_alignments), n_aligned=n_aligned, aligned_bases=total,
                identity=round(min(idents), 4) if idents else "", places=";".join(sorted(places)),
                cls=cls, named=named, hits=dict(sorted(hits.items(), key=lambda kv: (-kv[1], kv[0]))),
                gene_bases=gene_bases, multicopy=multicopy, n_equal=n_equal,
                copy_genes=copies if multicopy else [], identical=sorted(identical))


def judge_pair(ev, other, th):
    """How the instrument's answer for an old gene stands to one gene of the target (a recorded successor, an
    answer of a tool, a control's own gene or its neighbour):

    `same` (the gene named), `copy` (a multi-copy gene's transcripts align equally well to it), `part` (not named, but it holds at least `part_share` of the aligned bases or has at least
    that share of its own exon bases covered), `touch` (it holds some bases), `elsewhere`
    (aligned to genes, not to this one), `no_gene` (aligned, no gene there), `unaligned` (the instrument abstains)."""
    if ev["cls"] in ("unaligned", "no_sequence"):
        return ev["cls"]
    if other in ev["named"]:
        return "same"
    if other in ev.get("copy_genes", ()):
        return "copy"
    b = ev["hits"].get(other, 0)
    own = ev["gene_bases"].get(other) or 0
    ps = th["link"]["part_share"]
    if b and (b / ev["aligned_bases"] >= ps or (own and b / own >= ps)):
        return "part"
    if b:
        return "touch"
    if ev["cls"] == "none":
        return "no_gene"
    return "elsewhere"
