"""Part 5.4 of the table of analyses made after the opening: the committees, NCBI and UniProt (experiments `connected`
and `authority_record`).

- 4.1 and 4.2 (connected, human, the census's `main` units of the sealed half whose truth is a gene): route A reads the
  maker's own history first (NCBI's `gene_history` to the surviving GeneID, then Ensembl's table of the target release
  for it; UniProt's file of secondary accessions to the primary, then Ensembl's tables of the target release for it)
  and, where that gives no gene, the release's table walked (the experiment's `release_walk`); route B is route A with
  IDTrack's default call where A gives no gene. Each route's answer is scored by the experiment's one rule
  (`connected.score.classify`); the shares right and on another gene with the experiment's bootstrap over clusters
  (`connected.score.bootstrap_share`) and the paired differences IDTrack less A and B less A
  (`connected.paired.paired_boot`), each interval from the experiment's seed;
- 4.3 (connected): the units of the same half that the database's own record marks withdrawn or deleted, and those
  IDTrack answers with a gene, with Wilson's interval;
- 4.4 (authority_record, the sealed half's lines of the symbols the committee knows): the paired difference of the
  committee's checker less IDTrack in parts, by IDTrack's outcome on the lines the checker reads right;
- 4.5 (authority_record, the names only one database used): the share of the form `LOC<number>`, and on those lines
  NCBI's own files read directly against IDTrack;
- 4.6 (authority_record, every changed symbol of the sealed half): each route's share right, the files tried in turn
  and then IDTrack, and the paired difference of the last two with the experiment's bootstrap over committee
  identifiers (`authority_record.stats.cluster_boot`, as `authority_record.score.paired`);
- 4.7 (connected, read from the experiment's published summaries of the sealed half): the identifiers the database's
  own record withdrew or deleted that the careful route (the release's table walked) answers with a gene, beside
  IDTrack's of row 4.3; and the second reading of the deleted unreviewed accessions by their last sequence (the
  experiment's sample): those whose sequence lies in a gene of today, the share of them each route answers with
  that gene, and of those whose sequence lies in no gene, the share IDTrack answers with a gene.
"""

from __future__ import annotations

import collections
import gzip
import re

from idtrack_reproducibility.paper.after.common import REPOSITORY, one, points, read_tsv, rel, row, share
from idtrack_reproducibility.paper.sources import LABEL

PART = "5.4"
ORGANISM = "homo_sapiens"
FAMILIES = {"ncbi_gene": "ncbi", "uniprot_unreviewed": "uniprot_unreviewed"}
"""The families of rows 4.1 to 4.3 by the word their names use."""
LOC = re.compile(r"^LOC(\d+)$")
"""NCBI's provisional name of a gene: `LOC` and its GeneID."""


# ---- connected ----------------------------------------------------------------------------------------------------


def _units():
    import pandas as pd

    from idtrack_reproducibility.experiments.connected import common as C
    from idtrack_reproducibility.paper.sources import LABEL

    path = f"{C.derived_dir('score')}/units_{ORGANISM}_idtrack-{LABEL}.tsv.gz"
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False), path


def maker_genes(units) -> dict:
    """{(family, identifier): the genes of the target release the maker's own history file and Ensembl's table of the
    target give it}: NCBI's history followed to a GeneID listed today (`connected.truth.ncbi_resolve`), then
    Ensembl's table of NCBI GeneIDs; a secondary UniProt accession to its primaries (`connected.truth.read_sec_ac`),
    then Ensembl's tables of both UniProt sections. Every other unit has no genes here."""
    from idtrack_reproducibility.experiments.connected import common as C
    from idtrack_reproducibility.experiments.connected import score as SC
    from idtrack_reproducibility.experiments.connected import truth as TR

    current, history = TR.read_gene_info(ORGANISM), TR.read_gene_history(ORGANISM)
    entrez = SC.biomart_table(ORGANISM, "ncbi_gene")
    uniprot = [SC.biomart_table(ORGANISM, f) for f in C.UNIPROT_FAMILIES]
    secondary = TR.read_sec_ac(set(units.loc[units["family"].isin(C.UNIPROT_FAMILIES), "identifier"]))
    out = {}
    for fam, ident in zip(units["family"], units["identifier"]):
        genes = set()
        if fam == "ncbi_gene":
            _, final = TR.ncbi_resolve(ident, current, history)
            genes = set(entrez.get(final, ())) if final else set()
        elif fam in C.UNIPROT_FAMILIES:
            for p in secondary.get(ident, ()):
                for table in uniprot:
                    genes |= table.get(p, set())
        out[(fam, ident)] = genes
    return out


def connected() -> list:
    """Rows 4.1, 4.2 and 4.3."""
    import numpy as np

    from idtrack_reproducibility.experiments import sealed_twin as ST
    from idtrack_reproducibility.experiments.connected import common as C
    from idtrack_reproducibility.experiments.connected import paired as PA
    from idtrack_reproducibility.experiments.connected import score as SC

    units, path = _units()
    units = units[units["family"].isin(FAMILIES) & (units["stratum"] == "main")]
    maker = maker_genes(units)
    files = {"ncbi_gene": "truth/homo_sapiens/ncbi/gene_history.tsv.gz; truth/homo_sapiens/ncbi/Homo_sapiens.gene_info"
                          f".gz; truth/homo_sapiens/biomart/{C.LAST_RELEASE}/entrez.tsv",
             "uniprot_unreviewed": f"truth/_shared/uniprot/sec_ac.txt.gz; truth/homo_sapiens/biomart/{C.LAST_RELEASE}"
                                   f"/sptrembl.tsv; truth/homo_sapiens/biomart/{C.LAST_RELEASE}/swissprot.tsv"}
    out = []
    for fam, word in FAMILIES.items():
        whole = units[units["family"] == fam]
        part = {h: d for h, d, _ in ST.frame_halves(whole, SC.EXPERIMENT, "identifier", "fold")}["sealed"].copy()
        first = [C.join_set(maker[(fam, i)]) for i in part["identifier"]]
        part["a"] = [m or w for m, w in zip(first, part["release_walk_answer"])]
        part["b"] = [m or w for m, w in zip(first, part["idtrack_inferred_answer"])]
        for r in ("a", "b"):
            part[f"{r}_class"] = [SC.classify(x, k, g) for x, k, g in zip(part[r], part["truth_kind"],
                                                                           part["truth_genes"])]
        genes = part[part["truth_kind"] == "genes"]
        clusters = genes["cluster"].where(genes["cluster"] != "", genes["identifier"]).to_numpy()
        n = len(genes)
        source = f"{rel(path)}; {files[fam]}"
        what = {"ncbi_gene": "NCBI gene ids", "uniprot_unreviewed": "unreviewed UniProt accessions"}[fam]
        history = {"ncbi_gene": "NCBI's history file read to the surviving GeneID, then Ensembl's table of the target "
                                "release", "uniprot_unreviewed": "UniProt's file of secondary accessions read to the "
                                "primary, then Ensembl's tables of the target release"}[fam]
        routes = {"history_first": f"route A ({history}; the release's table walked where that gives no gene)",
                  "history_then_idtrack": f"route B ({history}; IDTrack's default call where that gives no gene)",
                  "idtrack": "IDTrack's default call"}
        row_ = "4.1" if fam == "ncbi_gene" else "4.2"
        population = (f"the human {what} of the census (stratum main) of the sealed half whose truth by the maker's "
                      f"record is a gene")
        for r, col in (("history_first", "a_class"), ("history_then_idtrack", "b_class"),
                       ("idtrack", "idtrack_inferred_class")):
            for c, cword in (("right", "right"), ("other_gene", "on another gene")):
                if r == "idtrack" and c == "right":
                    continue  # IDTrack's share right on these units is a stated number
                flags = (genes[col] == c).to_numpy()
                lo, hi = SC.bootstrap_share(flags, clusters, np.random.default_rng(SC.SEED))
                name = c if c == "right" else "another_gene"
                out.append(row(PART, row_, f"after.connected.{word}.{r}_{name}", "connected", "sealed", "share",
                               share(int(flags.sum()), n), f"of {population}, the share {routes[r]} reads {cword}",
                               source, k=int(flags.sum()), n=n, low=lo, high=hi, interval="bootstrap over clusters"))
        for a, b in (("idtrack_inferred_class", "a_class"), ("b_class", "a_class")):
            x = (genes[a] == "right").to_numpy(int)
            y = (genes[b] == "right").to_numpy(int)
            lo, hi = PA.paired_boot(x - y, clusters, np.random.default_rng(SC.SEED))
            name = ("idtrack_minus_history_first" if a.startswith("idtrack") else
                    "history_then_idtrack_minus_history_first")
            words = "IDTrack's default call" if a.startswith("idtrack") else "route B"
            out.append(row(PART, row_, f"after.connected.{word}.{name}", "connected", "sealed", "points",
                           points(share(int(x.sum() - y.sum()), n)), f"on {population}, the share {words} reads right "
                           "less the share route A reads right, paired", source, n=n, low=points(lo), high=points(hi),
                           interval="bootstrap over clusters"))
        none = part[part["truth_kind"] == "none"]
        answered = int((none["idtrack_inferred_class"] == "answered_truth_none").sum())
        lo, hi = SC.wilson(answered, len(none))
        gone = {"ncbi_gene": "withdrawn", "uniprot_unreviewed": "deleted"}[fam]
        out.append(row(PART, "4.3", f"after.connected.{word}.{gone}", "connected", "sealed", "count", len(none),
                       f"of the human {what} of the census (stratum main) of the sealed half, those the database's "
                       f"own record marks {gone} (their right answer is none)", rel(path), k=len(none), n=len(part)))
        out.append(row(PART, "4.3", f"after.connected.{word}.{gone}_answered", "connected", "sealed", "share",
                       share(answered, len(none)), f"of those {gone}, the share IDTrack's default call answers with a "
                       "gene", rel(path), k=answered, n=len(none), low=lo, high=hi, interval="wilson"))
    return out


# ---- authority_record ---------------------------------------------------------------------------------------------


class NcbiFiles:
    """NCBI's own files of the organism, read directly: the experiment's table of each GeneID's fate by NCBI's history
    (`authority_record.ncbi`: alive, or replaced and followed to a GeneID listed today), NCBI's pairing of GeneIDs
    with Ensembl genes (`gene2ensembl`) and its gene table (`gene_info`: official symbols, synonyms, the Ensembl genes
    of its cross-references)."""

    def __init__(self):
        import os

        from idtrack_reproducibility.experiments.authority_record import committees as K
        from idtrack_reproducibility.experiments.authority_record import ncbi as NC
        from idtrack_reproducibility.experiments.authority_record import store as S
        from idtrack_reproducibility.experiments.authority_record.lines import read_gz

        self.fate_path = os.path.join(S.tables_dir(), f"ncbi_fate_{ORGANISM}.tsv.gz")
        self.fate = {r["ncbi_gene_id"]: r for r in read_gz(self.fate_path)}
        self.pairing_path = S.truth_file(ORGANISM, "ncbi/gene2ensembl.tsv.gz")
        self.pairing = {g: {e.split(".")[0] for e in es} for g, es in K.ncbi_gene2ensembl(self.pairing_path).items()}
        self.info_path = S.truth_file(ORGANISM, NC.FILES[ORGANISM][1])
        self.official, self.synonym = collections.defaultdict(set), collections.defaultdict(set)
        with gzip.open(self.info_path, "rt", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("#"):
                    continue
                f = line.rstrip("\n").split("\t")
                self.official[f[2]].add(f[1])
                for s in f[4].split("|"):
                    if s and s != "-":
                        self.synonym[s].add(f[1])
        self.discontinued = collections.defaultdict(set)
        for g, r in self.fate.items():
            if r["fate"] == "replaced" and r["discontinued_symbol"]:
                self.discontinued[r["discontinued_symbol"]].add(r["current_id"])

    def sources(self) -> str:
        return "; ".join(rel(p) for p in (self.fate_path, self.pairing_path, self.info_path))

    def today(self, gene_id: str, pairing_only: bool = False) -> set:
        """The Ensembl genes of the GeneID listed today that a GeneID leads to: NCBI's pairing, else (unless
        `pairing_only`) the Ensembl genes of its gene table's cross-references; none for a GeneID discontinued."""
        r = self.fate.get(gene_id)
        if not r or r["fate"] not in ("alive", "replaced"):
            return set()
        genes = self.pairing.get(r["current_id"], set())
        if genes or pairing_only:
            return set(genes)
        return {x.split(".")[0] for x in r["ensembl_ncbi_today"].split(";") if x}

    def loc(self, symbol: str, pairing_only: bool = False) -> set:
        """A name `LOC<number>` read as GeneID <number> (`today`); any other name, no gene."""
        m = LOC.match(symbol)
        return self.today(m.group(1), pairing_only) if m else set()

    def table(self, symbol: str) -> set:
        """NCBI's gene table as an updater: the GeneIDs whose official symbol the name is, else those that list it as
        a synonym, else the GeneIDs listed today that replaced a GeneID discontinued under that name; their genes
        (`today`; several genes: a tie)."""
        ids = self.official.get(symbol) or self.synonym.get(symbol) or self.discontinued.get(symbol) or set()
        return set().union(*(self.today(g) for g in ids)) if ids else set()


def authority_record() -> list:
    """Rows 4.4, 4.5 and 4.6."""
    import os

    from idtrack_reproducibility.experiments.authority_record import score as AS
    from idtrack_reproducibility.experiments.authority_record import stats as STS
    from idtrack_reproducibility.experiments.authority_record import store as S
    from idtrack_reproducibility.paper.sources import LABEL

    answers = os.path.join(S.exp_dir(), "answers", f"symbols_{ORGANISM}_idtrack-{LABEL}.tsv.gz")
    lines, ans, _ = AS.load("symbols", ORGANISM, answers)
    scored = AS.score("symbols", lines, ans)
    source = (f"{rel(os.path.join(S.exp_dir(), 'lines', f'symbols_{ORGANISM}.tsv.gz'))}; "
              f"{rel(os.path.join(S.exp_dir(), 'routes', f'symbols_{ORGANISM}.tsv.gz'))}; {rel(answers)}")
    out = []

    # 4.4: the committee's margin in parts
    by = collections.defaultdict(dict)
    for r in scored:
        if r["outcome"] in AS.SCORED and AS.committee_knows(r):
            by[r["qid"]][r["route"]] = r
    pairs = [(v["idtrack_inferred"], v["updater"]) for v in by.values() if "idtrack_inferred" in v and "updater" in v]
    both, _ = AS.halves(pairs, lambda p: p[0]["unit"], lambda p: p[0]["fold"])["sealed"]
    total = sum(a["weight"] for a, _ in both)
    parts = collections.Counter()
    lines_of = collections.Counter()
    for a, b in both:
        if b["outcome"] == "right" and a["outcome"] != "right":
            parts[a["outcome"]] += a["weight"]
            lines_of[a["outcome"]] += 1
        if a["outcome"] == "right" and b["outcome"] != "right":
            parts["idtrack_only"] += a["weight"]
            lines_of["idtrack_only"] += 1
    population = ("on the sealed half's lines of the changed symbols the committee's current file reads to a gene, "
                  "paired")
    for name, value, k, words in (
            ("ties", parts["tie_right"], lines_of["tie_right"], "the lines the committee's checker reads right and "
             "IDTrack answers with a tie that holds the committee's gene"),
            ("no_answer", parts["lost"], lines_of["lost"], "the lines the checker reads right and IDTrack answers "
             "with no gene"),
            ("another_gene_net", parts["wrong"] - parts["idtrack_only"], lines_of["wrong"] - lines_of["idtrack_only"],
             "the lines the checker reads right and IDTrack answers with another gene, less the lines IDTrack reads "
             "right and the checker does not")):
        out.append(row(PART, "4.4", f"after.authority_record.committee_margin.{name}", "authority_record", "sealed",
                       "points", points(share(value, total)), f"{population}: the part of the checker's share right "
                       f"less IDTrack's made by {words}, in points of the paired lines", source, k=k, n=len(both)))

    # 4.5: the names only one database used
    ncbi = NcbiFiles()
    one = [lines[r["qid"]] for r in scored if r["route"] == "idtrack_inferred" and r["outcome"] in AS.SCORED
           and AS.one_database(r)]
    one, _ = AS.halves(one)["sealed"]
    locs = [ln for ln in one if LOC.match(ln["identifier"])]
    source45 = f"{source}; {ncbi.sources()}"
    out.append(row(PART, "4.5", "after.authority_record.one_database.loc_form", "authority_record", "sealed", "share",
                   share(len(locs), len(one)), "of the sealed half's lines of the changed symbols of NCBI's era that "
                   "the committee's current file does not read, the share whose name has the form LOC and a number",
                   source, k=len(locs), n=len(one)))
    for name, answer, words in (
            ("ncbi_files_right", lambda ln: ncbi.loc(ln["identifier"]), "NCBI's own files read directly (the number "
             "as a GeneID, NCBI's history to the GeneID listed today, its pairing with Ensembl genes, else its gene "
             "table's Ensembl genes)"),
            ("pairing_file_right", lambda ln: ncbi.loc(ln["identifier"], pairing_only=True), "NCBI's history and its "
             "pairing with Ensembl genes alone"),
            ("idtrack_right", lambda ln: ans[ln["qid"]]["idtrack_inferred"]["targets"], "IDTrack's default call")):
        k = sum(AS.outcome(answer(ln), ln["truth"]) == "right" for ln in locs)
        out.append(row(PART, "4.5", f"after.authority_record.one_database.loc.{name}", "authority_record", "sealed",
                       "share", share(k, len(locs)), f"of those lines of the form LOC and a number, the share {words} "
                       "reads right", source45, k=k, n=len(locs)))

    # 4.6: every changed symbol, the files in turn and then IDTrack
    changed = [ln for ln in lines.values() if ln["stratum"] == "changed" and ln["truth"]]
    changed, _ = AS.halves(changed)["sealed"]
    stored = lambda route: lambda ln: ans[ln["qid"]][route]["targets"]  # noqa: E731
    routes = {
        "exact": (stored("exact_symbol"), "exact matching of the symbol"),
        "release_walk": (stored("release_aware"), "the release's table walked"),
        "ncbi_table": (lambda ln: ncbi.table(ln["identifier"]), "NCBI's gene table as an updater (official symbol, "
                       "else synonyms, else a name its history discontinued; then NCBI's files to Ensembl genes)"),
        "committee": (stored("updater"), "the committee's checker (its current file)"),
        "idtrack": (stored("idtrack_inferred"), "IDTrack's default call"),
    }
    files = lambda ln: (routes["committee"][0](ln) or ncbi.loc(ln["identifier"])  # noqa: E731
                        or routes["ncbi_table"][0](ln))
    routes["files"] = (files, "the files in turn (the committee's checker, then a name LOC and a number read in "
                              "NCBI's files, then NCBI's gene table)")
    routes["files_then_idtrack"] = (lambda ln: files(ln) or routes["idtrack"][0](ln),
                                    "the files in turn, then IDTrack's default call where they give no gene")
    right = {}
    units = len({ln["unit"] for ln in changed})
    population = (f"of the sealed half's lines of changed symbols of every kind ({len(changed)} lines of {units} "
                  "committee identifiers)")
    for name, (answer, words) in routes.items():
        right[name] = [AS.outcome(answer(ln), ln["truth"]) == "right" for ln in changed]
        k = sum(right[name])
        out.append(row(PART, "4.6", f"after.authority_record.changed.{name}_right", "authority_record", "sealed",
                       "share", share(k, len(changed)), f"{population}, the share {words} reads right", source45,
                       k=k, n=len(changed)))
    diff = [dict(unit=ln["unit"], w=float(ln["weight"] or 1), d=float(a) - float(b))
            for ln, a, b in zip(changed, right["files_then_idtrack"], right["files"])]
    est, lo, hi = STS.cluster_boot(diff, lambda r: r["unit"], lambda r: r["d"], weight=lambda r: r["w"], B=500)
    out.append(row(PART, "4.6", "after.authority_record.changed.files_then_idtrack_minus_files", "authority_record",
                   "sealed", "points", points(est), f"{population}, the share the files in turn then IDTrack read "
                   "right less the share the files in turn read right, paired", source45, n=len(changed),
                   low=points(lo), high=points(hi), interval="bootstrap over committee identifiers"))
    return out


# ---- connected: what the published summaries say of the withdrawn identifiers -----------------------------------


SUMMARIES = f"results/experiments/sealed/connected/derived/score/{{what}}_{ORGANISM}_idtrack-{LABEL}_sealed.tsv"
"""The connected experiment's summaries of the sealed half (`summary`, `second_reading`), relative to the
repository."""


def withdrawn_rows() -> list:
    """Row 4.7: of the identifiers the database's own record withdrew or deleted (truth: no gene), the share the
    careful route (the release's table walked) answers with a gene; the second reading of the deleted unreviewed
    accessions by their last sequence: those whose sequence lies in a gene of today, the share each route answers
    with that gene, and of those whose sequence lies in no gene, the share IDTrack answers with a gene. Wilson's
    interval, as row 4.3."""
    from idtrack_reproducibility.experiments.connected import score as SC

    out = []
    src = SUMMARIES.format(what="summary")
    summary = read_tsv(REPOSITORY / src)
    for fam, word in FAMILIES.items():
        r = one(summary, family=fam, stratum="main", organism=ORGANISM, route="release_walk", fold="sealed")
        k, n = int(r["answered_truth_none"]), int(r["truth_none"])
        gone = {"ncbi_gene": "withdrawn", "uniprot_unreviewed": "deleted"}[fam]
        what = {"ncbi_gene": "NCBI gene ids", "uniprot_unreviewed": "unreviewed UniProt accessions"}[fam]
        lo, hi = SC.wilson(k, n)
        out.append(row(PART, "4.7", f"after.connected.{word}.{gone}_answered_release_walk", "connected", "sealed",
                       "share", share(k, n), f"of the human {what} of the census (stratum main) of the sealed half "
                       f"that the database's own record marks {gone}, the share the release's table walked answers "
                       "with a gene", src, k=k, n=n, low=lo, high=hi, interval="wilson"))
    src = SUMMARIES.format(what="second_reading")
    second = read_tsv(REPOSITORY / src)
    pick = dict(second_truth="sequence_of_declared_none", family="uniprot_unreviewed", organism=ORGANISM,
                fold="sealed")
    pop = ("the experiment's sample of the deleted human unreviewed UniProt accessions of the census (sealed half), "
           "read again by the last sequence of each")
    idt = one(second, route="idtrack_inferred", **pick)
    walk = one(second, route="release_walk", **pick)
    if (idt["truth_genes"], idt["truth_none"]) != (walk["truth_genes"], walk["truth_none"]):
        raise ValueError("the two routes of the second reading are not read on the same accessions")
    genes, none_, units = int(idt["truth_genes"]), int(idt["truth_none"]), int(idt["units"])
    stem = "after.connected.uniprot_unreviewed.second_reading"
    out.append(row(PART, "4.7", f"{stem}.in_a_gene", "connected", "sealed", "count", genes,
                   f"{pop}: those whose sequence lies in a gene of today", src, k=genes, n=units))
    for r, name, words in ((idt, "idtrack_right", "IDTrack's default call"),
                           (walk, "release_walk_right", "the release's table walked")):
        k = int(r["right"])
        lo, hi = SC.wilson(k, genes)
        out.append(row(PART, "4.7", f"{stem}.{name}", "connected", "sealed", "share", share(k, genes),
                       f"{pop}: of those whose sequence lies in a gene of today, the share {words} answers with that "
                       "gene", src, k=k, n=genes, low=lo, high=hi, interval="wilson"))
    k = int(idt["answered_truth_none"])
    lo, hi = SC.wilson(k, none_)
    out.append(row(PART, "4.7", f"{stem}.idtrack_answered_none", "connected", "sealed", "share", share(k, none_),
                   f"{pop}: of those whose sequence lies in no gene of today, the share IDTrack's default call "
                   "answers with a gene", src, k=k, n=none_, low=lo, high=hi, interval="wilson"))
    return out


def rows() -> list:
    """Every row of part 5.4."""
    return connected() + authority_record() + withdrawn_rows()
