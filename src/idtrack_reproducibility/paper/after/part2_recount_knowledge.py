"""Part 5.2 of the table of analyses made after the opening: recounted molecules and the census of symbols (experiments
`recount` and `knowledge`).

- 2.1 (recount, release 93 to the target within one assembly, the per-gene tables of each route with their sealed
  twins): the detected genes of the pilot library's sealed half that exact matching by gene id misplaces, by each
  route's answer (the molecules' gene alone; a tie that holds it; a tie without it; one other gene; nothing); the
  genes of the class "id kept at both releases while the plurality of molecules moved to another id" among the
  detected genes, in the pilot and over the human libraries; the ties over every held-out gene of the class; and the
  share of those genes' molecules each route places on another gene;
- 2.2 (knowledge, the census of approved human symbols, both halves, the rows every route decides): the symbols
  IDTrack, given no release, answers with one gene that is not the gene of the committee's own column, beside the
  updater's count; then of those, read against the gene table of the target release: the same name on both genes and
  its parts, and the rest by kind;
- 2.3 (knowledge, the same census): the symbols the second updater (limma's table of aliases) answers with another
  gene, each with the symbol it returns, and what the tables it reads and HGNC's present file hold for them.
"""

from __future__ import annotations

import collections

from idtrack_reproducibility.paper.after.common import data_root, read_tsv, rel, row, share

PART = "5.2"
CATEGORIES = ("right", "tie_with_gene", "tie_without_gene", "another_gene", "nothing")
"""A route's answer for a gene, against the plurality of its molecules: the molecules' gene alone; several genes
among them the molecules' gene; several genes without it; one other gene (the kept id or another); no gene."""
ROUTES = {"idtrack": "idtrack_{label}", "record": "release_aware_tiers", "symbol": "exact_symbol"}
"""The routes of row 2.1 by the word their names use: IDTrack (the default call), Ensembl's record walked through its
tiers given the release, a join by symbol."""
WORDS = {"idtrack": "IDTrack", "record": "Ensembl's record walked through its tiers", "symbol": "a join by symbol"}
PILOT = "pbmc_1k_v3"


def _pair(library):
    from idtrack_reproducibility.target import TARGET

    return f"experiments/recount/truth/{library}/exon50/93_{TARGET}"


def human_libraries() -> list[str]:
    """The recount's human libraries (`recount.sources.LIBRARIES`), in their order."""
    from idtrack_reproducibility.experiments.recount import sources

    return [name for name, lib in sources.LIBRARIES.items() if lib["organism"] == "homo_sapiens"]


def gene_table(library: str, route: str):
    """A route's per-gene table of the pair, its published file and its sealed twin together, by gene."""
    import pandas as pd

    from idtrack_reproducibility.paper.sources import LABEL

    folder = data_root() / _pair(library)
    name = route.format(label=LABEL)
    files = [folder / f"genes_{name}.tsv"] + [f for f in [folder / f"genes_{name}_sealed.tsv"] if f.exists()]
    t = pd.concat([pd.read_csv(f, sep="\t", dtype={"answers": str, "top_gene": str}, keep_default_na=False)
                   for f in files])
    if t["a_gene"].duplicated().any():
        raise ValueError(f"{library} {name}: a gene twice in the table and its twin")
    return t.set_index("a_gene")


def category(r) -> str:
    """The category of one gene's answer (`CATEGORIES`)."""
    n = int(r["n_answers"])
    if n == 0:
        return "nothing"
    if n > 1:
        return "tie_with_gene" if str(r["ambiguous_has_top"]) == "True" else "tie_without_gene"
    return "right" if r["answers"] == r["top_gene"] else "another_gene"


def _held(df, half):
    from idtrack_reproducibility.experiments.recount import score as RS

    return {h: rows for h, rows, _ in RS.halves(df)}[half]


def _class(df):
    return df[df["kept_id_moved"].astype(str) == "True"]


def recount() -> list:
    """Row 2.1."""
    from idtrack_reproducibility.experiments.recount import score as RS
    from idtrack_reproducibility.paper.sources import LABEL

    libs = human_libraries()
    tables = {lib: {w: gene_table(lib, r) for w, r in ROUTES.items()} for lib in libs}
    main = {lib: RS.part(gene_table(lib, "exact_id").reset_index(), "main") for lib in libs}
    detected = {lib: m[m["cell_fraction"].astype(float) >= RS.DETECTED] for lib, m in main.items()}
    src = lambda lib: "; ".join(f"{_pair(lib)}/genes_{r}.tsv" for r in (  # noqa: E731
        "exact_id", f"idtrack_{LABEL}", f"idtrack_{LABEL}_sealed", "release_aware_tiers", "exact_symbol"))
    every = f"{_pair('<library>')}/genes_<route>.tsv with its sealed twin, the human libraries ({', '.join(libs)})"
    out = []

    def by_category(stem, genes_by_lib, words, routes, half, source):
        n = sum(len(g) for g in genes_by_lib.values())
        for w in routes:
            c = collections.Counter(category(tables[lib][w].loc[g]) for lib, gs in genes_by_lib.items() for g in gs)
            for cat in CATEGORIES:
                out.append(row(PART, "2.1", f"{stem}.{w}.{cat}", "recount", half, "count", c[cat],
                               f"{words}: those {WORDS[w]} answers {cat.replace('_', ' ')} (by the plurality of "
                               "their molecules)", source, k=c[cat], n=n))

    s = _held(detected[PILOT], "sealed")
    misplaced = {PILOT: list(s[s["gene_verdict"] == "misplaced"]["a_gene"])}
    by_category("after.recount.pilot_misplaced", misplaced, "of the detected genes of the pilot library's sealed half "
                "that exact matching by gene id places on another gene than the plurality of their molecules",
                ("idtrack", "record"), "sealed", src(PILOT))
    pilot_class = {PILOT: list(_class(s)["a_gene"])}
    n = len(pilot_class[PILOT])
    out.append(row(PART, "2.1", "after.recount.pilot_kept_id.genes", "recount", "sealed", "count", n,
                   "the detected genes of the pilot library's sealed half of the class whose id is kept at both "
                   "releases while the plurality of their molecules moved to another id", src(PILOT), k=n,
                   n=len(s)))
    b = _held(detected[PILOT], "both")
    out.append(row(PART, "2.1", "after.recount.pilot_kept_id.genes_both_halves", "recount", "both", "count",
                   len(_class(b)), "the same over both halves (the genes seen before the freeze left out)",
                   src(PILOT), k=len(_class(b)), n=len(b)))
    by_category("after.recount.pilot_kept_id", pilot_class, "of those genes of the sealed half",
                ("idtrack", "record", "symbol"), "sealed", src(PILOT))
    lib_class = {lib: list(_class(_held(detected[lib], "sealed"))["a_gene"]) for lib in libs}
    n = sum(len(g) for g in lib_class.values())
    out.append(row(PART, "2.1", "after.recount.libraries_kept_id.genes", "recount", "sealed", "count", n,
                   "the detected genes of the sealed half of the class, one per library and gene, over the human "
                   "libraries", every, k=n, n=sum(len(_held(detected[lib], "sealed")) for lib in libs)))
    by_category("after.recount.libraries_kept_id", lib_class, "of those genes", ("idtrack", "record"), "sealed",
                every)
    every_class = {lib: list(_class(_held(main[lib], "sealed"))["a_gene"]) for lib in libs}
    ties = [(lib, g) for lib, gs in every_class.items() for g in gs
            if category(tables[lib]["idtrack"].loc[g]) in ("tie_with_gene", "tie_without_gene")]
    k = sum(category(tables[lib]["idtrack"].loc[g]) == "tie_with_gene" for lib, g in ties)
    out.append(row(PART, "2.1", "after.recount.libraries_kept_id_every_gene.idtrack_ties", "recount", "sealed",
                   "count", len(ties), "of every gene of the class in the sealed half over the human libraries "
                   "(detected or not), those IDTrack answers with a tie", every, k=len(ties),
                   n=sum(len(g) for g in every_class.values())))
    out.append(row(PART, "2.1", "after.recount.libraries_kept_id_every_gene.idtrack_ties_with_gene", "recount",
                   "sealed", "share", share(k, len(ties)), "of those ties, the share that holds the molecules' gene",
                   every, k=k, n=len(ties)))
    for scope, libs_ in (("libraries", libs), ("pilot", [PILOT])):
        for w in ("record", "idtrack"):
            mol = another = 0
            for lib in libs_:
                t = tables[lib][w].loc[every_class[lib]]
                mol += int(t["molecules"].astype(float).sum())
                another += int(round(t["another_gene"].astype(float).sum()))
            where = "over the human libraries" if scope == "libraries" else "in the pilot library"
            out.append(row(PART, "2.1", f"after.recount.{scope}_kept_id_every_gene.{w}_molecules_another_gene",
                           "recount", "sealed", "share", share(another, mol),
                           f"of the molecules of every gene of the class in the sealed half {where}, the share "
                           f"{WORDS[w]} places on another gene (a tie places none on another gene)",
                           every if scope == "libraries" else src(PILOT), k=another, n=mol))
    return out


def _gene_table_of_target():
    from idtrack_reproducibility.target import TARGET

    rel = f"truth/homo_sapiens/gtf/genes_{TARGET}.tsv.gz"
    return {r["gene_id"]: r for r in read_tsv(data_root() / rel)}, rel


def _attached_committee_ids():
    """{Ensembl gene: the committee's identifiers Ensembl attaches to it} of the target release's display table."""
    from idtrack_reproducibility.target import TARGET

    rel = f"truth/homo_sapiens/core_display/{TARGET}.tsv.gz"
    out = collections.defaultdict(set)
    for r in read_tsv(data_root() / rel):
        if r["db_name"] == "HGNC":
            out[r["gene_id"].split(".")[0]].add(r["acc"])
    return out, rel


def knowledge() -> list:
    """Row 2.2."""
    import pandas as pd

    from idtrack_reproducibility.experiments import sealed_twin as ST
    from idtrack_reproducibility.experiments.knowledge import names as N
    from idtrack_reproducibility.experiments.knowledge import paths as P
    from idtrack_reproducibility.experiments.knowledge import score as KS
    from idtrack_reproducibility.paper.sources import LABEL

    path = P.scores(LABEL, "lines.tsv.gz")
    lines = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    census = lines[lines["collection"] == "census_hgnc"]
    census = census[KS.decided_by_all(census)]
    census = census.assign(unit=KS.unit_of(census))
    both = {h: d for h, d, _ in ST.frame_halves(census, KS.EXPERIMENT, "unit", "fold")}["both"]
    wrong = both[both["idtrack_none_out"] == "wrong"]
    updater = int((both["seurat_today_out"] == "wrong").sum())
    target, current = N.Hgnc(P.hgnc_target_path()), N.Hgnc()
    genes, genes_rel = _gene_table_of_target()
    attached, attached_rel = _attached_committee_ids()
    classes = gene_table_classes()
    same, rest = [], []
    for r in wrong.itertuples():
        c = target.ensembl.get(r.truth)
        i = [a for a in r.idtrack_none_answer.split("|") if a]
        gc, gi = genes.get(c), (genes.get(i[0]) if len(i) == 1 else None)
        if len(i) == 1 and i[0] != c and gc and gi and gc["gene_name"] == r.symbol and gi["gene_name"] == r.symbol:
            same.append((r, c, i[0], gc, gi))
        else:
            rest.append((r, c, i, gc, gi))
    overlap = [t for t in same if t[3]["seqname"] == t[4]["seqname"] and int(t[3]["start"]) <= int(t[4]["end"])
               and int(t[4]["start"]) <= int(t[3]["end"])]
    pseudo = lambda g: "pseudogene" in g["gene_biotype"]  # noqa: E731
    lnc = lambda g: g["gene_biotype"] == "lncRNA"  # noqa: E731
    mixed = [t for t in same if (pseudo(t[3]) and lnc(t[4])) or (lnc(t[3]) and pseudo(t[4]))]
    patch = [t for t in rest if t[3] and t[3]["region"] != "primary" and len(t[2]) == 1 and t[4] is not None
             and t[4]["region"] == "primary"]
    several = [t for t in rest if len(t[2]) > 1 and t not in patch]
    others = [t for t in rest if t not in patch and t not in several]
    judged = [t for t in same if t[1] in classes and float(classes[t[1]]["molecules"]) >= 20]
    source = (f"{rel(path)}: rows of census_hgnc that every route decides; {rel(P.hgnc_target_path())}; "
              f"{rel(P.truth(*P.HGNC_CURRENT))}; {genes_rel}; {attached_rel}; {_pair(PILOT)}/classes.tsv")
    n = len(both)
    out = [row(PART, "2.2", "after.knowledge.approved_another_gene.idtrack", "knowledge", "both", "count", len(wrong),
               "of the approved human symbols of the census of symbols that every route decides (both halves), those "
               "IDTrack, given no release, answers with one gene id that is not the gene of the committee's own "
               "column", source, k=len(wrong), n=n),
           row(PART, "2.2", "after.knowledge.approved_another_gene.updater", "knowledge", "both", "count", updater,
               "of the same symbols, those the updater answers with another gene", source, k=updater, n=n)]
    w = len(wrong)
    parts = (
        ("same_name", len(same), w, "of those IDTrack answers with another gene, those for which the committee's "
         "gene and IDTrack's gene are both genes of the target release and both carry the symbol as their name"),
        ("same_name.committee_id_attached_to_both", sum(t[0].truth in attached[t[1]] and t[0].truth in attached[t[2]]
                                                        for t in same), len(same),
         "of those of the same name, those to both genes of which Ensembl attaches the committee's identifier of "
         "the symbol"),
        ("same_name.overlapping", len(overlap), len(same), "of those of the same name, those whose two genes overlap "
         "on one sequence region"),
        ("same_name.pseudogene_and_lncrna", len(mixed), len(same), "of those of the same name, those of which one gene "
         "is a pseudogene and the other a long non-coding RNA gene"),
        ("same_name.pseudogene_and_lncrna.committee_pseudogene", sum(pseudo(t[3]) for t in mixed), len(mixed),
         "of those, the ones where the committee's column names the pseudogene"),
        ("same_name.idtrack_higher_numbered", sum(int(t[2][4:]) > int(t[1][4:]) for t in same), len(same),
         "of those of the same name, those where IDTrack's gene id is the higher-numbered"),
        ("same_name.judged_by_pilot", len(judged), len(same), "of those of the same name, those whose committee's "
         "gene has at least 20 molecules in the pilot library's table of molecules per gene"),
        ("same_name.judged_by_pilot.idtrack_molecules_gene", sum(classes[t[1]]["top_gene"] == t[2] for t in judged),
         len(judged), "of those, the ones where IDTrack's gene is the plurality of the molecules' gene"),
        ("rest.committee_on_patch", len(patch), len(rest), "of those IDTrack answers with another gene and not of the "
         "same name, those where the committee's gene lies on a patch or alternate region and IDTrack's one gene on "
         "the primary assembly"),
        ("rest.several_genes", len(several), len(rest), "of the same, those IDTrack answers with several genes"),
        ("rest.others", len(others), len(rest), "of the same, the others"),
        ("rest.others.present_column_equals_idtrack", sum(len(t[2]) == 1 and current.ensembl.get(t[0].truth) == t[2][0]
                                                           for t in others), len(others),
         "of the others, those where the committee's present file names IDTrack's gene in its column"),
    )
    for name, k, n_, definition in parts:
        out.append(row(PART, "2.2", f"after.knowledge.approved_another_gene.idtrack.{name}", "knowledge", "both",
                       "count", k, definition, source, k=k, n=n_))
    return out


SECOND_UPDATER = "limma_table"
"""Row 2.3: the second updater of the stated key `knowledge.updater_second_swapped` (`paper.keys.routes`)."""


def second_updater() -> list:
    """Row 2.3: the approved human symbols of the census the second updater answers with another gene (the stated key
    `knowledge.updater_second_swapped`, both halves), each with the symbol it returns; and what the tables the updater
    reads hold for them (the R package's symbol and alias tables, as exported): those that are no symbol of its
    symbol table and an alias of the one gene it returns in its alias table; and those that the committee's present
    file lists as an alias or previous symbol of the returned gene."""
    from idtrack_reproducibility.experiments.knowledge import paths as P
    from idtrack_reproducibility.paper.sources import LABEL

    files = [P.scores(LABEL, "tables", f) for f in ("census_changed_by_updaters.tsv",
                                                    "census_changed_by_updaters_sealed.tsv")]
    swapped = sorted((r for f in files for r in read_tsv(f) if r["updater"] == SECOND_UPDATER),
                     key=lambda r: r["approved_symbol"])
    symbol_table, alias_table = P.updaters("org_hs_symbol.tsv.gz"), P.updaters("org_hs_alias.tsv.gz")
    symbols = {r["symbol"] for r in read_tsv(symbol_table)}
    aliases = collections.defaultdict(set)
    for r in read_tsv(alias_table):
        aliases[r["alias_symbol"]].add(r["symbol"])
    hgnc = {r["symbol"]: r for r in read_tsv(P.truth(*P.HGNC_CURRENT))}
    returned = [(r["approved_symbol"], r["returned"].split(" (")[0]) for r in swapped]
    by_alias = sum(s not in symbols and aliases.get(s) == {t} for s, t in returned)
    committee = sum(s in (hgnc.get(t, {}).get("alias_symbol", "") + "|" + hgnc.get(t, {}).get("prev_symbol", ""))
                    .split("|") for s, t in returned)
    src = "; ".join(rel(p) for p in files)
    pop = ("the approved human symbols of the census the second updater (limma's table of aliases) answers with "
           "another gene, both halves")
    n = len(swapped)
    return [row(PART, "2.3", "after.knowledge.second_updater.swapped", "knowledge", "both", "text",
                "; ".join(f"{s} to {t}" for s, t in returned), f"{pop}: each symbol and the symbol returned", src, n=n),
            row(PART, "2.3", "after.knowledge.second_updater.sealed", "knowledge", "sealed", "count",
                sum(r["fold"] == "sealed" for r in swapped), f"{pop}: those of the sealed half", src,
                k=sum(r["fold"] == "sealed" for r in swapped), n=n),
            row(PART, "2.3", "after.knowledge.second_updater.alias_of_returned", "knowledge", "both", "count",
                by_alias, f"{pop}: those that the package's symbol table does not hold and its alias table lists as "
                "an alias of exactly one gene, the gene returned", f"{src}; {rel(symbol_table)}; {rel(alias_table)}",
                k=by_alias, n=n),
            row(PART, "2.3", "after.knowledge.second_updater.committee_lists_for_returned", "knowledge", "both",
                "count", committee, f"{pop}: those that the committee's present file lists as an alias or previous "
                "symbol of the gene returned", f"{src}; {rel(P.truth(*P.HGNC_CURRENT))}", k=committee, n=n)]


def gene_table_classes():
    """{gene of release 93: its row} of the pilot library's table of molecules per gene (`classes.tsv`)."""
    return {r["a_gene"]: r for r in read_tsv(data_root() / _pair(PILOT) / "classes.tsv")}


def rows() -> list:
    """Every row of part 5.2."""
    return recount() + knowledge() + second_updater()
