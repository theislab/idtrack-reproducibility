"""The truth by a protein's own sequence, shared by the tasks on protein tables (`proteomes`, `network`, `pqtl`).

**The rule** (fixed before any route was scored, as the connected experiment's): a protein sequence names the genes
of the target release's primary assembly with a translation identical to it; where none is identical, the genes whose
translation DIAMOND aligns at 95 % identity or more over 90 % or more of the query's length and of the translation's
length (the best bit score, ties kept); otherwise no gene. A sequence identical (or similar) only to translations of
genes off the primary assembly names no gene of the target and is marked so.

**The sequences of UniProt accessions** (`Uniprot`): an isoform's sequence from UniProt's current file of isoforms
(`uniprot_sprot_varsplic`); a current entry's sequence from UniProt's current entries of the organism; a secondary
accession's primary entry (`sec_ac`, one primary only); a deleted entry's last version from UniSave (stored responses);
an accession UniProt deleted (`delac_sp`, `delac_tr`) without a stored last version has no sequence.

Where the files are: the target release's translations of human and mouse and UniProt's current entries of human and
mouse in the connected experiment's store (`raw/ensembl/release-<target>/fasta/<organism>/pep/`,
`raw/uniprot/proteome/`), read where they lie; of the other organisms in the task's own store (`fetch_translations`,
`fetch_uniprot`). UniProt's shared files and the organism's mapping file in the data root's truth folder.
"""
import collections
import glob
import gzip
import hashlib
import os
import subprocess

from idtrack_reproducibility import rawfile
from idtrack_reproducibility.experiments.crossmodal import common as C
from idtrack_reproducibility.experiments.crossmodal import store

ENSEMBL = "https://ftp.ensembl.org/pub"
UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
UNISAVE = "https://rest.uniprot.org/unisave"
CONNECTED_ORGANISMS = ("homo_sapiens", "mus_musculus")
IDENTITY, COVERAGE = 95.0, 0.90


def _species(organism):
    return organism[0].upper() + organism[1:]


def fetch_translations(task, organism, release):
    """Ensembl's translations (pep.all) of an organism at a release, with its folder's CHECKSUMS, into
    `raw/<task>/ensembl/release-<r>/<organism>/` (the file's name read from the folder's listing); returns the file.
    The listing and the file are needed: one that cannot be had stops the step, naming the organism, the release and
    the request (the attempts stay in the store under their own names, and the step submitted again asks what it
    lacks), as does a listing that names no translations file: no release is read as one without translations. The
    folder's CHECKSUMS, which nothing reads, may be Ensembl's own answer that the folder has none (`store.refusal`)."""
    import re

    base = f"{ENSEMBL}/release-{release}/fasta/{organism}/pep/"
    where = f"ensembl/release-{release}/{organism}"
    listing = store.needed(task, store.fetch(task, base, f"{where}/listing.html"), f"{where}/listing.html", base)
    m = re.search(r'href="([^"]+\.pep\.all\.fa\.gz)"', open(listing).read())
    if not m:
        raise SystemExit(f"{task}: Ensembl's translations of {organism} at release {release}: the folder's listing "
                         f"names no translations file ({base})")
    name = m.group(1)
    if not store.fetch(task, base + "CHECKSUMS", f"{where}/CHECKSUMS"):
        print(organism, release, "CHECKSUMS:", store.refusal(task, f"{where}/CHECKSUMS", base + "CHECKSUMS"),
              flush=True)
    return store.needed(task, store.fetch(task, base + name, f"{where}/{name}"), f"{where}/{name}", base + name)


def translations_file(task, organism, release=C.TARGET):
    """The pep.all file of an organism at a release: the connected experiment's for human and mouse at the target, else
    the one `fetch_translations` stored for the task."""
    if release == C.TARGET and organism in CONNECTED_ORGANISMS:
        hits = glob.glob(C.other_store("connected", "raw", "ensembl", f"release-{release}", "fasta", organism, "pep",
                                       "*.pep.all.fa.gz"))
        if hits:
            return hits[0]
    hits = glob.glob(C.raw(task, "ensembl", f"release-{release}", organism, "*.pep.all.fa.gz")) or \
        glob.glob(C.raw(task, "ensembl", f"release-{release}", f"{_species(organism)}.*.pep.all.fa.gz"))
    return hits[0] if hits else None


def protein_sequences(path):
    """{protein id without version: sequence} of a pep.all file."""
    with C.open_text(path) as fh:
        return {C.base(h.split()[0]): norm(s) for h, s in read_fasta(fh)}


def read_fasta(handle):
    name, seq = None, []
    for line in handle:
        line = line.rstrip("\n")
        if line.startswith(">"):
            if name is not None:
                yield name, "".join(seq)
            name, seq = line[1:], []
        else:
            seq.append(line.strip())
    if name is not None:
        yield name, "".join(seq)


def norm(s):
    return s.upper().replace("*", "").strip()


def digest(s):
    return hashlib.sha1(norm(s).encode()).hexdigest()


class Translations:
    """An organism's translations at a release: {protein id: (gene, primary, sequence)} and the proteins of each
    sequence; a gene is primary when it is a gene of the release's primary assembly (Ensembl's gene table)."""

    def __init__(self, path, organism, release=C.TARGET):
        genes = set(C.ensembl_genes(organism, release)["gene_id"])
        self.path, self.tr, self.by_seq = path, {}, collections.defaultdict(list)
        with C.open_text(path) as fh:
            for head, seq in read_fasta(fh):
                f = head.split()
                prot = C.base(f[0])
                gene = next((C.base(x.split(":", 1)[1]) for x in f if x.startswith("gene:")), "")
                s = norm(seq)
                self.tr[prot] = (gene, gene in genes, s)
                self.by_seq[digest(s)].append(prot)

    def identical(self, seq):
        """(primary genes, genes off the primary assembly) whose translation is the sequence."""
        hits = self.by_seq.get(digest(seq), [])
        return (frozenset(self.tr[h][0] for h in hits if self.tr[h][1]),
                frozenset(self.tr[h][0] for h in hits if not self.tr[h][1]))


def diamond_binary():
    return os.environ.get("IDTRACK_CROSSMODAL_DIAMOND", "diamond")


BLASTP = ("--max-target-seqs", "50", "--id", "90", "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "qlen",
          "slen", "bitscore", "qstart", "qend", "sstart", "send")


def truth_of(queries, trans, workdir, tag, threads=8):
    """{query: (kind, genes, off-primary genes)} by the rule of the module; `kind` is `identical`, `similar`,
    `identical_off_primary`, `similar_off_primary`, `no_gene` or `no_sequence`.

    DIAMOND's database and hits are kept in `workdir` for the next run, each named by what it is made from: the
    database by the sha256 of the translations' file (`pep_<sha256[:16]>.dmnd`), the hits by the database's name, the
    search's options and the queries. So a file kept is read again only where it was made from the same files and
    asked the same; another release's translations make another database."""
    out, rest = {}, {}
    for q, s in queries.items():
        s = norm(s)
        if not s:
            out[q] = ("no_sequence", frozenset(), frozenset())
            continue
        prim, off = trans.identical(s)
        if prim or off:
            out[q] = ("identical" if prim else "identical_off_primary", prim, off)
        else:
            rest[q] = s
    if not rest:
        return out
    os.makedirs(workdir, exist_ok=True)
    db = os.path.join(workdir, f"pep_{store.sha256(trans.path)[:16]}.dmnd")
    if not os.path.exists(db):  # made under a temporary name and renamed: a stopped run leaves none to reuse
        with rawfile.create(db, ".dmnd") as fh:  # DIAMOND keeps a name that ends in .dmnd as it is
            tmp = fh.name
        try:
            subprocess.run([diamond_binary(), "makedb", "--in", trans.path, "-d", tmp, "--quiet"], check=True)
        except BaseException:
            os.remove(tmp)
            raise
        rawfile.publish(tmp, db, derived=True)
    asked = "\t".join((os.path.basename(db),) + BLASTP) + "\n"
    asked += "".join(f">{q}\n{s}\n" for q, s in sorted(rest.items()))
    key = hashlib.sha1(asked.encode()).hexdigest()[:12]
    hits_path = os.path.join(workdir, f"{tag}_{key}_hits.tsv")
    if not os.path.exists(hits_path):
        qfa = os.path.join(workdir, f"{tag}_{key}_queries.fa")
        with open(qfa, "w") as fh:
            for q, s in sorted(rest.items()):
                fh.write(f">{q}\n{s}\n")
        subprocess.run([diamond_binary(), "blastp", "-q", qfa, "-d", db, "-o", hits_path + ".part", "--quiet",
                        "--threads", str(threads), *BLASTP], check=True)
        os.replace(hits_path + ".part", hits_path)
    best = {}
    with open(hits_path) as fh:
        for line in fh:
            q, sid, pid, _ln, qlen, slen, bits, qs, qe, ss, se = line.rstrip("\n").split("\t")
            pid, bits = float(pid), float(bits)
            if pid < IDENTITY or (int(qe) - int(qs) + 1) / int(qlen) < COVERAGE or \
                    (int(se) - int(ss) + 1) / int(slen) < COVERAGE:
                continue
            prot = C.base(sid)
            if prot not in trans.tr:
                continue
            cur = best.get(q)
            if cur is None or bits > cur[0]:
                best[q] = (bits, [prot])
            elif bits == cur[0]:
                cur[1].append(prot)
    for q in rest:
        if q in best:
            hits = best[q][1]
            prim = frozenset(trans.tr[h][0] for h in hits if trans.tr[h][1])
            off = frozenset(trans.tr[h][0] for h in hits if not trans.tr[h][1])
            out[q] = ("similar" if prim else "similar_off_primary", prim, off)
        else:
            out[q] = ("no_gene", frozenset(), frozenset())
    return out


# --- UniProt's record --------------------------------------------------------------------------------------------

OX = {k: f"OX={v} " for k, v in C.TAXON.items()}


def fetch_uniprot(task, organism):
    """UniProt's current entries of an organism (reviewed and unreviewed, FASTA), once, into
    `raw/<task>/uniprot/<organism>_current.fasta.gz`."""
    path = f"uniprot/{organism}_current.fasta.gz"
    return store.needed(task, store.fetch(task, UNIPROT_STREAM, path,
                                          params={"format": "fasta", "compressed": "true",
                                                  "query": f"organism_id:{C.TAXON[organism]}"}),
                        path, UNIPROT_STREAM)


def uniprot_current_file(task, organism):
    if organism in CONNECTED_ORGANISMS:
        p = C.other_store("connected", "raw", "uniprot", "proteome", f"{organism}_current.fasta.gz")
        if os.path.exists(p):
            return p
    return C.raw(task, "uniprot", f"{organism}_current.fasta.gz")


def plain(acc):
    """An accession out of a FASTA header's form (`sp|P12345|NAME_HUMAN`), else the string."""
    parts = acc.split("|")
    return parts[1] if len(parts) >= 3 and parts[0] in ("sp", "tr") else acc


def entry(acc):
    """The entry of an accession: the header read and the isoform suffix removed."""
    return plain(acc).split("-")[0]


class Uniprot:
    """UniProt's record for a set of accessions (entries) of an organism."""

    def __init__(self, organism, wanted, current_file, unisave_dirs=()):
        wanted = set(wanted)
        self.seq = {}
        with C.open_text(current_file) as fh:
            for h, s in read_fasta(fh):
                self.seq[h.split("|")[1]] = s
        with C.open_text(os.path.join(C.CFG.get().truth, "_shared", "uniprot", "uniprot_sprot_varsplic.fasta.gz")) \
                as fh:
            ox = OX[organism]
            for h, s in read_fasta(fh):
                if ox in h + " ":
                    self.seq[h.split("|")[1]] = s
        self.sec = collections.defaultdict(set)
        with C.open_text(os.path.join(C.CFG.get().truth, "_shared", "uniprot", "sec_ac.txt.gz")) as fh:
            go = False
            for line in fh:
                if line.startswith("____"):
                    go = True
                    continue
                f = line.split()
                if go and len(f) == 2 and f[0] in wanted:
                    self.sec[f[0]].add(f[1])
        self.deleted = set()
        for name in ("delac_sp.txt.gz", "delac_tr.txt.gz"):
            with C.open_text(os.path.join(C.CFG.get().truth, "_shared", "uniprot", name)) as fh:
                for line in fh:
                    s = line.strip()
                    if s in wanted:
                        self.deleted.add(s)
        self.xref, self.geneid = {}, {}
        with C.open_text(C.truth(organism, "uniprot", "idmapping_selected.tab.gz")) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                self.xref[f[0]] = frozenset(C.base(x.strip()) for x in f[18].split(";") if x.strip()) \
                    if len(f) > 18 else frozenset()
                self.geneid[f[0]] = frozenset(x.strip() for x in f[2].split(";") if x.strip())
        self.unisave = {}
        for d in unisave_dirs:
            for p in glob.glob(os.path.join(d, "*.fasta")):
                acc = os.path.basename(p)[:-6]
                if acc in wanted and acc not in self.unisave:
                    recs = list(read_fasta(open(p)))
                    if recs:
                        self.unisave[acc] = recs[0][1]

    def status(self, acc):
        """The record status of an accession's entry: `live`, `secondary`, `deleted`, `unknown`."""
        e = entry(acc)
        if e in self.xref or e in self.seq:
            return "live"
        if e in self.sec:
            return "secondary"
        if e in self.deleted:
            return "deleted"
        return "unknown"

    def sequence(self, acc):
        """(sequence, how) of an accession by the module's rule."""
        a = plain(acc)
        if a in self.seq:
            return self.seq[a], "isoform" if "-" in a else "current"
        e = a.split("-")[0]
        if e in self.sec:
            prim = sorted(self.sec[e])
            if len(prim) == 1 and prim[0] in self.seq:
                return self.seq[prim[0]], "secondary_to_primary"
            return "", "secondary_split_or_missing"
        if e in self.unisave:
            return self.unisave[e], "unisave_last_version"
        if e in self.seq:
            return self.seq[e], "entry_of_isoform"
        if e in self.deleted:
            return "", "deleted_no_sequence"
        return "", "unknown"

    def record(self, acc):
        """UniProt's record as its mapping service answers it: the entry (header read, suffix removed), a secondary
        accession to its primaries, then UniProt's Ensembl cross-reference."""
        e = entry(acc)
        if e in self.xref:
            return self.xref[e]
        if e in self.sec:
            return frozenset().union(*[self.xref.get(p, frozenset()) for p in self.sec[e]])
        return frozenset()

    def record_geneid(self, acc):
        e = entry(acc)
        if e in self.geneid:
            return self.geneid[e]
        if e in self.sec:
            return frozenset().union(*[self.geneid.get(p, frozenset()) for p in self.sec[e]])
        return frozenset()


def fetch_unisave(task, accessions):
    """UniSave's versions of each entry (FASTA; the first record is the last version), once per entry, one connection,
    into `raw/<task>/unisave/<entry>.fasta`; an entry stored by an earlier fetch is never asked again. An entry has no
    stored last version only on UniSave's own answer that it keeps none (`store.refusal`); a failure for a passing
    reason stops the step."""
    index = store.read_index(task)
    got = 0
    for acc in sorted(accessions):
        if f"unisave/{acc}.fasta" in index:
            continue
        if store.fetch(task, f"{UNISAVE}/{acc}", f"unisave/{acc}.fasta", params={"format": "fasta"}, index=index):
            got += 1
        else:
            print(acc, "no stored last version:", store.refusal(task, f"unisave/{acc}.fasta", f"{UNISAVE}/{acc}"),
                  flush=True)
    return got
