"""The stand-in of the experiment `contests` (_standins/__init__.py)."""
from idtrack_reproducibility.experiments import exercise as EX
from idtrack_reproducibility.experiments import _standins as SI

STATEMENTS = ("record", "content", "place", "keys")


def _gz(path):
    """A text stream into a gzip file without a time in its header."""
    import gzip
    import io
    return io.TextIOWrapper(gzip.GzipFile(path, "wb", mtime=0), encoding="utf-8", newline="")


class History:
    """Ensembl's record of one organism as the harness reads it (`make_queries.Truth`: the gene tables of every release
    and the gene events of the target's core database), with the assembly of each release and the relation of two."""

    def __init__(self, organism, target):
        import os

        from idtrack_reproducibility.harness import harness_lib as H
        from idtrack_reproducibility.harness.make_queries import Truth

        self.organism, self.target = organism, target
        self.t = Truth(organism, target)
        self.assembly = dict(self.t.assembly)
        if not self.assembly:  # no gene tables: the assemblies the mapping sessions name
            for s in sorted(self.t.sessions.values(), key=lambda s: H.rel_int(s["new_release"])):
                for side in ("old", "new"):
                    if s[f"{side}_assembly"]:
                        self.assembly[H.rel_int(s[f"{side}_release"])] = s[f"{side}_assembly"]
        self.chains = os.path.join(H.truth_dir(organism), "chain")

    def assembly_at(self, release):
        known = [r for r in self.assembly if r <= release]
        return self.assembly[max(known)] if known else ""

    def _chain(self, a, b):
        import os
        return os.path.exists(os.path.join(self.chains, f"{a}_to_{b}.chain.gz"))

    def relation(self, a, b):
        """`same` where one assembly serves both releases; `chain` where Ensembl's chain maps the earlier one onto the
        later, directly or through the assembly that follows the earlier one; else `none`."""
        earlier, later = self.assembly_at(min(a, b)), self.assembly_at(max(a, b))
        if earlier == later:
            return "same"
        after = [self.assembly[r] for r in sorted(self.assembly) if r > min(a, b) and self.assembly[r] != earlier]
        nxt = after[0] if after else ""
        if self._chain(earlier, later) or (nxt and self._chain(earlier, nxt) and (nxt == later
                                                                                  or self._chain(nxt, later))):
            return "chain"
        return "none"

    def record(self, gene, a, b):
        """The genes of b that Ensembl's gene events reach from the gene at a, and its own id where b lists it."""
        out = set(self.t.walk_fwd(gene, a, b, strict=False, living=True)) if a < b else set()
        if gene in self.t.present and b in self.t.present[gene]:
            out.add(gene)
        return sorted(out)


def _row(kind, gene, versions, a, b, relation, own, genes):
    """A row of the reference (`reference.COLUMNS`) whose four statements name `genes`."""
    return dict(set=kind, gene_id=gene, read=a, target=b, relation=relation, versions=";".join(versions),
                own_listed=int(own), record=";".join(genes), record_forked=0,
                top="one_gene:" if len(genes) < 2 else "several_forks:", content=";".join(genes),
                votes=";".join(f"{g}:1" for g in genes), transcripts=len(genes),
                how=f"kept_transcript:{len(genes)}" if genes else "", candidates="", place=";".join(genes),
                place_compared=1, keys=";".join(genes), keys_by=";".join(f"{g}:" for g in genes), nearest="",
                first_holder="", first_release="", first_reach="")


def _units(h, organism, committees, experiments):
    """[(set, gene id, versions, read, target)] of the reference: every gene id the target does not list, read at its
    last release (an organism without gene tables: the retired ids of the committees' table of the experiment
    `authority_record`, at their last release), and every gene id listed at a release from which a stored truth reads
    (`reference.run`: the recount's pairs to the target, the expression compendium's two releases)."""
    import os

    from idtrack_reproducibility.experiments.authority_record.lines import read_gz
    from idtrack_reproducibility.experiments.contests import pairs as TR
    from idtrack_reproducibility.experiments.expression_twice import sources as EXS

    t, b = h.t, h.target
    out = []
    if t.rels:
        for gene in sorted(t.present):
            if b in t.present[gene]:
                continue
            last = max(t.present[gene])
            out.append(("retired", gene, [f"{gene}.{t.genes[last][gene]['gene_version']}"], last, b))
    else:
        for r in read_gz(os.path.join(committees, f"ensembl_ids_{organism}.tsv.gz")):
            if r["retired"] == "1" and r["last_release"]:
                out.append(("retired", r["gene_id"], [r["gene_id"]], int(r["last_release"]), b))
        out.sort(key=lambda x: x[1])
    mine = TR.belongs_to(set(t.present))
    pairs = sorted({(a, b) for a in TR.molecule_reads(os.path.join(experiments, "recount", "truth"), b, mine)
                    if a in t.genes})
    old, new = EXS.RELEASES[EXS.OLD]["ensembl"], EXS.RELEASES[EXS.NEW]["ensembl"]
    if TR.expression_ids(os.path.join(experiments, "expression_twice", "score", "truth.tsv"), mine) \
            and old in t.genes and new in t.genes:
        pairs.append((old, new))
    for a, target in pairs:
        for gene in sorted(t.genes[a]):
            out.append(("listed", gene, [f"{gene}.{t.genes[a][gene]['gene_version']}"], a, target))
    return out


def _sealed(organism, rows, ctx, experiments, committees, held_out):
    """The keys of the rows each of whose units under the truths the contests judge it by is sealed as drawn
    (`truths.Table.unit_of`, the truths loaded as `contest.load_truths` loads them; the organism held out: its
    committees alone, as `contest.held_out` reads them)."""
    import os

    from idtrack_reproducibility.experiments.contests import contest as CT
    from idtrack_reproducibility.experiments.contests import truths as TT

    reference = [dict(r, read=int(r["read"]), target=int(r["target"])) for r in rows]
    if held_out:
        path = os.path.join(committees, f"ensembl_ids_{organism}.tsv.gz")
        b = max(r["target"] for r in reference if r["set"] == "retired")
        tables = [TT.committees(path, b, "named"), TT.committees(path, b, "any")]
        lineage = {}
    else:
        sequence = os.path.join(experiments, "sequence", "products", "full")
        tables = list(CT.load_truths([organism], {organism: reference}, sequence, committees,
                                     os.path.join(experiments, "recount", "truth"),
                                     os.path.join(experiments, "expression_twice", "score", "truth.tsv")).values())
        lineage = TT.lineages(os.path.join(sequence, organism, "queries.tsv.gz"))
    out = set()
    for r in reference:
        key = (r["gene_id"], r["read"], r["target"])
        units = [u for u in (t.unit_of(key, lineage)[0] for t in tables) if u]
        if units and all(ctx.empty(u) for u in units):
            out.add(key)
    return out


@SI.register("contests")
def contests(ctx):
    """The graph's readings the contests read, from Ensembl's record without the package:

    - `reference/<organism>.tsv.gz` (the step `reference`; the organism held out, `reference_held_out`): the units of
      the reference (`_units`), each with its four statements naming the same genes: Ensembl's gene-level record walked
      from the release read to the target (`make_queries.Truth.walk_fwd`, every successor, an id living on both sides
      of a session kept), and the gene's own id where the target lists it. No fork, nearest place, first holder or
      key is read; the relation of the assemblies is read from Ensembl's chain files (`History.relation`);
    - `reference/<organism>_listed.tsv`: per release before the target, its ids, those the target lists, and those
      the target lists in the same version (unchanged); no contest of statements (the four agree);
    - `reference/<organism>_forks.tsv`: the forks of Ensembl's gene events by relation of their session's assemblies;
    - `reference/<organism>_census.json`: the retired ids per relation and pattern of the four statements;
    - `keys/<organism>.tsv` (`key_continuity`) and `schemes/homo_sapiens.tsv` with its twin (`scheme_readings`): their
      header alone (no key passes between genes; no string is read by a scheme).

    A row is the question of one unit per truth that judges it (`truths.Table.unit_of`: the lineage for sequence, the
    committee identifier, the gene id for molecules and expression): its four statements are empty where every one of
    those units is sealed (`_sealed`). The census, the listed counts and the forks are the graph's own and stay. The
    files of one unit (the organism held out, the schemes) are written once."""
    import csv
    import json
    import os

    from idtrack_reproducibility import config as CFG
    from idtrack_reproducibility.experiments.contests import keys_continuity as KC
    from idtrack_reproducibility.experiments.contests import reference as RF
    from idtrack_reproducibility.experiments.contests import scheme_readings as SR
    from idtrack_reproducibility.experiments.contests import steps as ST
    from idtrack_reproducibility.harness import harness_lib as H
    from idtrack_reproducibility.target import TARGET

    experiments = CFG.get().experiments
    committees = os.path.join(experiments, "authority_record", "tables")
    base = (EX.LABEL, "reference")
    todo = [(o, False) for o in ctx.organisms if o != ST.HELD_OUT]
    if not os.path.lexists(ctx.path(*base, f"{ST.HELD_OUT}.tsv.gz")):
        todo.append((ST.HELD_OUT, True))
    for org, held_out in todo:
        h = History(org, TARGET)
        rows = [_row(kind, g, vs, a, b, h.relation(a, b), g in h.t.genes.get(b, ()), h.record(g, a, b))
                for kind, g, vs, a, b in _units(h, org, committees, experiments)]
        sealed = _sealed(org, rows, ctx, experiments, committees, held_out) if ctx.sealed_empty else set()
        with _gz(ctx.dst(*base, f"{org}.tsv.gz")) as fh:
            w = csv.DictWriter(fh, fieldnames=RF.COLUMNS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in rows:
                key = (r["gene_id"], r["read"], r["target"])
                w.writerow(_row(r["set"], r["gene_id"], r["versions"].split(";"), r["read"], r["target"],
                                r["relation"], r["own_listed"], []) if key in sealed else r)
        if held_out:
            continue
        census = {}
        for r in rows:
            if r["set"] == "retired":
                c = census.setdefault(r["relation"], {"ids": 0, "patterns": {}})
                c["ids"] += 1
                bits = "".join("1" if r[k] else "0" for k in STATEMENTS)
                c["patterns"][bits] = c["patterns"].get(bits, 0) + 1
        with open(ctx.dst(*base, f"{org}_census.json"), "w") as fh:
            json.dump(dict(organism=org, census=dict(relations=census), units=dict(
                retired=sum(c["ids"] for c in census.values())), route="Ensembl's record without the package",
                label=EX.LABEL), fh, indent=1, sort_keys=True)
        t = h.t
        with open(ctx.dst(*base, f"{org}_listed.tsv"), "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["organism", "read", "target", "relation"] + list(RF.LISTED_COUNTS),
                               delimiter="\t", lineterminator="\n", restval=0)
            w.writeheader()
            at_b = t.genes.get(TARGET, {})
            for a in sorted(r for r in t.genes if r < TARGET):
                genes = t.genes[a]
                w.writerow(dict(organism=org, read=a, target=TARGET, relation=h.relation(a, TARGET),
                                listed=len(genes), listed_at_target=sum(1 for g in genes if g in at_b),
                                unchanged=sum(1 for g, x in genes.items() if g in at_b
                                              and at_b[g]["gene_version"] == x["gene_version"])))
        forks = {}
        for s, succ in t.succ.items():
            x = t.sessions[s]
            rel = h.relation(H.rel_int(x["old_release"]), H.rel_int(x["new_release"]))
            for _old, new in succ.items():
                size = len({n for n in new if n})
                if size:
                    forks[("gene", rel, size)] = forks.get(("gene", rel, size), 0) + 1
        with open(ctx.dst(*base, f"{org}_forks.tsv"), "w") as fh:
            fh.write("organism\tlevel\trelation\tsize\tforks\n")
            for (level, rel, size), k in sorted(forks.items()):
                fh.write(f"{org}\t{level}\t{rel}\t{size}\t{k}\n")
        with open(ctx.dst(EX.LABEL, "keys", f"{org}.tsv"), "w") as fh:
            fh.write("\t".join(KC.COLUMNS) + "\n")
    for sealed in (False, True):
        name = f"homo_sapiens{'_sealed' if sealed else ''}.tsv"
        if not os.path.lexists(ctx.path(EX.LABEL, "schemes", name)):
            with open(ctx.dst(EX.LABEL, "schemes", name), "w") as fh:
                fh.write("\t".join(SR.COLUMNS) + "\n")
