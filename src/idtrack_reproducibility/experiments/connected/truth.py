"""The truth by the database's own record, per identifier of the census.

**UniProt accessions** (UniProt's files of release 2026_04 in the data root's truth folder): an accession in
``sec_ac.txt`` is *secondary* (merged into the primary it names: its genes are the primary's); one in ``delac_sp.txt``
or ``delac_tr.txt.gz`` is *deleted* (the maker declares the entry gone: the right answer is none); one that is a
primary of the organism's ``idmapping_selected.tab.gz`` is *primary*. An entry name (``1A01_HUMAN``: early releases attached them under UniProt's database names) is read
through UniProt's table of entry names to its current accession, or is not current. A primary's genes by the record are the Ensembl
genes UniProt cross-references (``Ensembl`` column; versions dropped); a primary without one is *undecided by the
record* (its sequence decides, ``sequence``). An accession in none of the files is *absent from the files*.

**NCBI gene ids** (NCBI's ``gene_info``, ``gene_history`` and ``gene2ensembl`` of the organism): a current GeneID's
genes are those ``gene2ensembl`` pairs it with; a discontinued one is followed through ``gene_history`` to the GeneID
that replaced it (a chain to its end), or is *withdrawn* (replaced by ``-``: the right answer is none). A current
GeneID that ``gene2ensembl`` pairs with no Ensembl gene is undecided by the record.

**RefSeq protein accessions** (RefSeq release 238's ``accession2geneid`` of the organism, then the GeneID as above):
an accession of the release is *current*, with its GeneID's genes; one absent from the release is *removed* (no
longer a record of RefSeq: the right answer by the maker's declaration is none; its sequence is read second).

Each row: organism, family, identifier, record_status, record_genes (``;``-joined base ids), record_answer (``genes``,
``none`` or ``undecided``), and the fold of the identifier.

    python -m idtrack_reproducibility.experiments.connected.truth <organism>

Reads ``derived/census/<organism>.tsv.gz`` and ``derived/truth/delac_tr_hits.txt`` (the census's accessions found in
``delac_tr.txt.gz``, made once by a stream of that 765 MB file); writes ``derived/truth/record_<organism>.tsv.gz``.
"""
import os
import sys

import pandas as pd

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.connected import common as C


def read_sec_ac(wanted):
    """{secondary: set of primaries} for the wanted accessions (sec_ac.txt: after the line of underscores)."""
    out = {}
    started = False
    with C.open_text(C.truth_file("_shared", "uniprot", "sec_ac.txt.gz")) as fh:
        for line in fh:
            if not started:
                started = line.startswith("____")
                continue
            parts = line.split()
            if len(parts) == 2 and parts[0] in wanted:
                out.setdefault(parts[0], set()).add(parts[1])
    return out


def read_delac_sp():
    out = set()
    started = False
    with C.open_text(C.truth_file("_shared", "uniprot", "delac_sp.txt.gz")) as fh:
        for line in fh:
            if not started:
                started = line.startswith("____")
                continue
            s = line.strip()
            if s and " " not in s:
                out.add(s)
    return out


def read_idmapping(organism):
    """{primary accession: (set of Ensembl gene base ids, set of NCBI GeneIDs)} (UniProt's idmapping_selected)."""
    out, names = {}, {}
    with C.open_text(C.truth_file(organism, "uniprot", "idmapping_selected.tab.gz")) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            genes = {C.base_id(x.strip()) for x in f[18].split(";") if x.strip()} if len(f) > 18 else set()
            geneids = {x.strip() for x in f[2].split(";") if x.strip()}
            out[f[0]] = (genes, geneids)
            names[f[1]] = f[0]
    return out, names


def uniprot_truth(census, organism):
    ids = set(census.identifier)
    sec = read_sec_ac(ids)
    delsp = read_delac_sp()
    hits_path = os.path.join(C.derived_dir("truth"), "delac_tr_hits.txt")
    with open(hits_path) as fh:
        deltr = {x.strip() for x in fh if x.strip()}
    idm, names = read_idmapping(organism)
    rows = []
    for acc in sorted(ids):
        if "_" in acc and acc not in idm:
            # an entry name (``<mnemonic>_<SPECIES>``, which early releases attached under UniProt's names): its
            # current entry by UniProt's table of names; an entry name no current entry carries is undecided
            primary = names.get(acc)
            genes = idm[primary][0] if primary else set()
            status = "entry_name_current" if primary else "entry_name_not_current"
            rows.append(dict(identifier=acc, record_status=status, record_genes=C.join_set(genes),
                             record_answer="genes" if genes else "undecided", primaries=primary or ""))
            continue
        if acc in idm:
            status, genes = "primary", idm[acc][0]
            primaries = ""
        elif acc in sec:
            status = "secondary"
            genes = set()
            for p in sec[acc]:
                genes |= idm.get(p, (set(), set()))[0]
            primaries = C.join_set(sec[acc])
        elif acc in delsp or acc in deltr:
            status, genes, primaries = "deleted", set(), ""
        else:
            status, genes, primaries = "absent_from_files", set(), ""
        if status == "deleted":
            answer = "none"
        elif genes:
            answer = "genes"
        else:
            answer = "undecided"
        rows.append(dict(identifier=acc, record_status=status, record_genes=C.join_set(genes), record_answer=answer,
                         primaries=primaries))
    return pd.DataFrame(rows)


def read_gene2ensembl(organism):
    out = {}
    with C.open_text(C.truth_file(organism, "ncbi", "gene2ensembl.tsv.gz")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == str(C.TAXON[organism]):
                out.setdefault(f[1], set()).add(C.base_id(f[2]))
    return out


def read_gene_info(organism):
    name = {"homo_sapiens": "Homo_sapiens", "mus_musculus": "Mus_musculus"}[organism]
    current = {}
    with C.open_text(C.truth_file(organism, "ncbi", f"{name}.gene_info.gz")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            current[f[1]] = f[9]  # type_of_gene
    return current


def read_gene_history(organism):
    out = {}
    with C.open_text(C.truth_file(organism, "ncbi", "gene_history.tsv.gz")) as fh:
        next(fh)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if f[0] == str(C.TAXON[organism]):
                out[f[2]] = f[1]
    return out


def ncbi_resolve(geneid, current, history):
    """(status, final GeneID or None): current, replaced (followed to the end), withdrawn, absent."""
    seen = set()
    g, status = geneid, None
    while g not in current:
        if g in seen or g not in history:
            return ("absent_from_files" if status is None else "replaced_to_absent"), None
        seen.add(g)
        nxt = history[g]
        if nxt == "-":
            return "withdrawn", None
        g, status = nxt, "replaced"
    return (status or "current"), g


def ncbi_truth(census, organism, g2e=None, current=None, history=None):
    g2e = read_gene2ensembl(organism) if g2e is None else g2e
    current = read_gene_info(organism) if current is None else current
    history = read_gene_history(organism) if history is None else history
    rows = []
    for gid in sorted(set(census.identifier)):
        status, final = ncbi_resolve(gid, current, history)
        genes = g2e.get(final, set()) if final else set()
        answer = "none" if status == "withdrawn" else ("genes" if genes else "undecided")
        rows.append(dict(identifier=gid, record_status=status, record_genes=C.join_set(genes), record_answer=answer,
                         final_geneid=final or "", gene_type=current.get(final, "") if final else ""))
    return pd.DataFrame(rows)


def refseq_truth(census, organism):
    acc2gene = {}
    with C.open_text(C.truth_file(organism, "refseq", "release238.accession2geneid.tsv.gz")) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4 and f[0] == str(C.TAXON[organism]):
                for acc in (f[2], f[3]):
                    if acc and acc != "na":
                        acc2gene[acc.split(".")[0]] = f[1]
    g2e, current, history = read_gene2ensembl(organism), read_gene_info(organism), read_gene_history(organism)
    rows = []
    for acc in sorted(set(census.identifier)):
        gid = acc2gene.get(acc.split(".")[0])
        if gid is None:
            rows.append(dict(identifier=acc, record_status="removed", record_genes="", record_answer="none",
                             final_geneid=""))
            continue
        status, final = ncbi_resolve(gid, current, history)
        genes = g2e.get(final, set()) if final else set()
        answer = "none" if status == "withdrawn" else ("genes" if genes else "undecided")
        rows.append(dict(identifier=acc, record_status="current" if status == "current" else f"current_gene_{status}",
                         record_genes=C.join_set(genes), record_answer=answer, final_geneid=final or ""))
    return pd.DataFrame(rows)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    organism = argv[0]
    census = C.read_tsv(os.path.join(C.derived_dir("census"), f"{organism}.tsv.gz"))
    parts = []
    for fam, part in census.groupby("family"):
        if fam in C.UNIPROT_FAMILIES:
            t = uniprot_truth(part, organism)
        elif fam == "ncbi_gene":
            t = ncbi_truth(part, organism)
        elif fam in C.REFSEQ_FAMILIES:
            t = refseq_truth(part, organism)
        else:
            continue
        t.insert(0, "family", fam)
        parts.append(t)
    df = pd.concat(parts, ignore_index=True)
    df.insert(0, "organism", organism)
    df["fold"] = [FO.fold(x) for x in df.identifier]
    out = os.path.join(C.derived_dir("truth"), f"record_{organism}.tsv.gz")
    C.write_tsv(df, out)
    units = census[(census.at_last_any == "False") & (census.at_last_other_assembly == "False")][["family", "identifier"]]
    u = units.merge(df, on=["family", "identifier"])
    print(organism, "record truth of the units (both halves; no answer of IDTrack):")
    print(u.groupby(["family", "record_status", "record_answer"]).size().to_string())
    return out


if __name__ == "__main__":
    main()
