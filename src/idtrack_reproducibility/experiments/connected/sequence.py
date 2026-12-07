"""The truth by sequence: the genes of the last release whose translation a protein accession's own sequence is.

Sequences, fetched once into the store:

- current UniProt entries of the organism: one stream of UniProt's REST (``uniprotkb/stream``, FASTA, by taxon); a
  secondary accession is read with its primary's sequence;
- deleted entries and entry names no current entry carries: the last version UniSave keeps (``unisave/<accession>``,
  every version as FASTA; the first record is the last version), one request per accession, for a seeded sample per
  stratum (``SAMPLE``);
- RefSeq accessions: NCBI's E-utilities, ``efetch`` (FASTA) in batches of 200, for a seeded sample per stratum, and
  ``esummary`` (the record's status and NCBI's comment) for every unit.

The match (thresholds fixed in advance, ``thresholds.toml``): a sequence identical to one or more translations of the
last release names their genes; otherwise DIAMOND (``blastp``, ``--very-sensitive``) against those translations, and
the hits with at least ``min_identity`` per cent identity over at least ``min_query_coverage`` per cent of the query;
the genes of the hits with the highest bit score (equal scores kept: a set) are the answer; no such hit is "none by
sequence". Genes on patches and alternative haplotypes (sequence regions named ``CHR_...``) are marked.

    python -m idtrack_reproducibility.experiments.connected.sequence fetch|fetch_uniprot|fetch_refseq <organism>
    python -m idtrack_reproducibility.experiments.connected.sequence match <organism>
"""
import gzip
import hashlib
import json
import os
import subprocess
import sys
import tomllib

import pandas as pd

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.connected import common as C
from idtrack_reproducibility.experiments.connected import store

HERE = os.path.dirname(__file__)
SAMPLE = 1000  # identifiers per stratum (organism, family, record status) whose sequence is fetched one by one
SAMPLE_SALT = "connected-sequence-sample:"
UNIPROT = "https://rest.uniprot.org/"
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL = "gene-id-benchmark-client"


def makedb(pep_path, db):
    """DIAMOND's database of the translations `pep_path` as `<db>.dmnd`, made under a temporary name of its own and
    then renamed (`rawfile`): a run that stops leaves no database under its name, which a later step reuses."""
    dest = db + ".dmnd"
    with rawfile.create(dest, ".dmnd") as fh:  # DIAMOND keeps a name that ends in .dmnd as it is
        tmp = fh.name
    try:
        subprocess.run([os.environ.get("DIAMOND", "diamond"), "makedb", "--in", pep_path, "-d", tmp, "--quiet"],
                       check=True)
    except BaseException:
        os.remove(tmp)
        raise
    return rawfile.publish(tmp, dest, derived=True)


def thresholds():
    with open(os.path.join(HERE, "thresholds.toml"), "rb") as fh:
        return tomllib.load(fh)["sequence"]


def sample_rank(identifier):
    return hashlib.sha256((SAMPLE_SALT + identifier).encode()).hexdigest()


def units_with_record(organism):
    census = C.read_tsv(os.path.join(C.derived_dir("census"), f"{organism}.tsv.gz"))
    units = census[(census.at_last_any == "False") & (census.at_last_other_assembly == "False")]
    rec = C.read_tsv(os.path.join(C.derived_dir("truth"), f"record_{organism}.tsv.gz"))
    return units[["family", "identifier", "last_release", "cluster"]].merge(rec, on=["family", "identifier"])


def read_fasta(handle):
    name, seq = None, []
    for line in handle:
        line = line.rstrip()
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:], []
        elif line:
            seq.append(line)
    if name is not None:
        yield name, "".join(seq)


def fetch(organism):
    fetch_uniprot(organism)
    fetch_refseq(organism)


def fetch_uniprot(organism):
    units = units_with_record(organism)
    index = store.read_index()
    # current UniProt entries of the organism
    path = f"uniprot/proteome/{organism}_current.fasta.gz"
    store.needed(store.fetch(UNIPROT + "uniprotkb/stream", path,
                             params={"query": f"organism_id:{C.TAXON[organism]}", "format": "fasta",
                                     "compressed": "true"}, index=index), path, UNIPROT + "uniprotkb/stream")
    # UniSave: a sample per stratum of deleted entries and entry names without a current entry
    uni = units[units.family.isin(C.UNIPROT_FAMILIES)
                & units.record_status.isin(["deleted", "entry_name_not_current", "absent_from_files"])]
    for (_fam, _st), part in uni.groupby(["family", "record_status"]):
        chosen = sorted(part.identifier, key=sample_rank)[:SAMPLE]
        for acc in chosen:
            if "_" in acc:
                continue  # an entry name is not an accession UniSave keeps
            path = f"uniprot/unisave/{acc}.fasta"
            if not store.fetch(UNIPROT + f"unisave/{acc}", path, params={"format": "fasta"}, index=index, retries=2):
                # no stored last version only on UniSave's own answer that it keeps none; a passing failure stops
                print(acc, "no stored last version:", store.refusal(path, UNIPROT + f"unisave/{acc}"), flush=True)


def fetch_refseq(organism):
    units = units_with_record(organism)
    index = store.read_index()
    # RefSeq: esummary for every unit, efetch for a sample per stratum
    ref = units[units.family.isin(C.REFSEQ_FAMILIES)]
    accs = sorted(set(ref.identifier))
    for i in range(0, len(accs), 200):
        batch = accs[i:i + 200]
        key = hashlib.sha256(",".join(batch).encode()).hexdigest()[:16]
        store.fetch(EUTILS + "esummary.fcgi", f"ncbi/esummary/{organism}_{key}.json", method="POST",
                    data={"db": "protein", "id": ",".join(batch), "retmode": "json", "tool": TOOL}, index=index)
    chosen = []
    for (_fam, _st), part in ref.groupby(["family", "record_status"]):
        chosen += sorted(part.identifier, key=sample_rank)[:SAMPLE]
    chosen = sorted(chosen)
    for i in range(0, len(chosen), 200):
        batch = chosen[i:i + 200]
        key = hashlib.sha256(",".join(batch).encode()).hexdigest()[:16]
        store.fetch(EUTILS + "efetch.fcgi", f"ncbi/efetch/{organism}_{key}.fasta", method="POST",
                    data={"db": "protein", "id": ",".join(batch), "rettype": "fasta", "retmode": "text", "tool": TOOL},
                    index=index)


def translations(organism):
    """{sequence: set of (gene base id, on a patch or haplotype)} of the last release's translations."""
    path = os.path.join(C.raw_dir(), "ensembl", C.ENSEMBL_PEP[organism])
    by_seq, genes_of = {}, {}
    with gzip.open(path, "rt") as fh:
        for name, seq in read_fasta(fh):
            fields = name.split()
            gene = next(f.split(":", 1)[1] for f in fields if f.startswith("gene:"))
            region = fields[2].split(":")[2] if len(fields) > 2 and fields[2].count(":") >= 2 else ""
            alt = region.startswith("CHR_")
            item = (C.base_id(gene), alt)
            by_seq.setdefault(seq, set()).add(item)
            genes_of[fields[0]] = item
    return by_seq, genes_of, path


def collect_queries(organism, units):
    """{identifier: (sequence, source)} for the units whose sequence is in the store."""
    out = {}
    cur = store.stored(f"uniprot/proteome/{organism}_current.fasta.gz")
    current = {}
    if cur:
        with gzip.open(cur, "rt") as fh:
            for name, seq in read_fasta(fh):
                acc = name.split("|")[1] if "|" in name else name.split()[0]
                current[acc] = seq
    for r in units.itertuples():
        if r.family in C.UNIPROT_FAMILIES:
            if r.record_status == "primary" and r.identifier in current:
                out[r.identifier] = (current[r.identifier], "uniprot_current")
            elif r.record_status in ("secondary", "entry_name_current"):
                prim = [p for p in r.primaries.split(";") if p in current]
                if len(prim) == 1:
                    out[r.identifier] = (current[prim[0]], "uniprot_primary_of_secondary")
            else:
                f = store.stored(f"uniprot/unisave/{r.identifier}.fasta")
                if f and os.path.getsize(f) > 0:
                    with open(f) as fh:
                        first = next(read_fasta(fh), None)
                    if first:
                        out[r.identifier] = (first[1], "unisave_last_version")
    for row in store.read_index().values():
        if row["path"].startswith(f"ncbi/efetch/{organism}_"):
            with open(os.path.join(C.raw_dir(), row["path"])) as fh:
                for name, seq in read_fasta(fh):
                    acc = name.split()[0].split(".")[0]
                    out[acc] = (seq, "ncbi_efetch")
    return out


def esummaries(organism):
    """{accession without version: (status, comment, replacedby)} from the stored esummary answers."""
    out = {}
    for row in store.read_index().values():
        if row["path"].startswith(f"ncbi/esummary/{organism}_"):
            with open(os.path.join(C.raw_dir(), row["path"])) as fh:
                res = json.load(fh).get("result", {})
            for uid in res.get("uids", []):
                d = res[uid]
                out[d.get("caption", "")] = (d.get("status", ""), d.get("comment", ""), d.get("replacedby", ""))
    return out


def match(organism):
    th = thresholds()
    units = units_with_record(organism)
    queries = collect_queries(organism, units)
    by_seq, genes_of, pep_path = translations(organism)
    rows, rest = {}, {}
    for acc, (seq, source) in queries.items():
        hit = by_seq.get(seq)
        if hit:
            rows[acc] = dict(identifier=acc, sequence_source=source, sequence_length=len(seq), sequence_match="exact",
                             sequence_genes=C.join_set(g for g, _a in hit),
                             sequence_alt_only=all(a for _g, a in hit), identity="100", query_coverage="100")
        else:
            rest[acc] = (seq, source)
    work = C.derived_dir("sequence", organism)
    if rest:
        qfa, db = os.path.join(work, "queries.fa"), os.path.join(work, "pep_target")
        with open(qfa, "w") as fo:
            for acc, (seq, _s) in rest.items():
                fo.write(f">{acc}\n{seq}\n")
        makedb(pep_path, db)
        hits = os.path.join(work, "hits.tsv")
        subprocess.run([os.environ.get("DIAMOND", "diamond"), "blastp", "-q", qfa, "-d", db, "-o", hits,
                        "--very-sensitive", "--max-target-seqs", "25", "--threads", str(th.get("threads", 4)),
                        "--quiet", "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen", "slen", "qstart",
                        "qend", "bitscore"], check=True)
        h = pd.read_csv(hits, sep="\t", header=None, names=["q", "s", "pident", "length", "qlen", "slen", "qstart",
                                                            "qend", "bitscore"])
        h["qcov"] = 100.0 * (h.qend - h.qstart + 1) / h.qlen
        ok = h[(h.pident >= th["min_identity"]) & (h.qcov >= th["min_query_coverage"])]
        for acc, part in ok.groupby("q"):
            top = part[part.bitscore == part.bitscore.max()]
            items = {genes_of[s.split()[0]] for s in top.s if s.split()[0] in genes_of}
            seq, source = rest[acc]
            rows[acc] = dict(identifier=acc, sequence_source=source, sequence_length=len(seq),
                             sequence_match="similar", sequence_genes=C.join_set(g for g, _a in items),
                             sequence_alt_only=all(a for _g, a in items), identity=str(top.pident.max()),
                             query_coverage=str(round(top.qcov.max(), 1)))
        for acc, (seq, source) in rest.items():
            if acc not in rows:
                best = h[h.q == acc]
                rows[acc] = dict(identifier=acc, sequence_source=source, sequence_length=len(seq),
                                 sequence_match="none", sequence_genes="", sequence_alt_only=False,
                                 identity=str(best.pident.max()) if len(best) else "",
                                 query_coverage=str(round(best.qcov.max(), 1)) if len(best) else "")
    df = pd.DataFrame(list(rows.values()))
    summ = esummaries(organism)
    if summ:
        df["ncbi_status"] = [summ.get(a, ("", "", ""))[0] for a in df.identifier]
    out = units.merge(df, on="identifier", how="left")
    if summ:
        out["ncbi_status"] = [summ.get(a, ("", "", ""))[0] for a in out.identifier]
        out["ncbi_comment"] = [summ.get(a, ("", "", ""))[1] for a in out.identifier]
        out["ncbi_replacedby"] = [summ.get(a, ("", "", ""))[2] for a in out.identifier]
    out = out.astype(object).fillna("")
    path = os.path.join(C.derived_dir("truth"), f"sequence_{organism}.tsv.gz")
    C.write_tsv(out, path)
    print(organism, "units", len(units), "with a sequence", len(df))
    print(out[out.sequence_match != ""].groupby(["family", "record_status", "sequence_match"]).size().to_string())
    return path


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    step, organism = argv[0], argv[1]
    {"fetch": fetch, "fetch_uniprot": fetch_uniprot, "fetch_refseq": fetch_refseq, "match": match}[step](organism)


if __name__ == "__main__":
    main()
