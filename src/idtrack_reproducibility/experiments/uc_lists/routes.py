"""Every route that does not use IDTrack, per row of every deposit, and the truth at the target release (no graph).

    python -m idtrack_reproducibility.experiments.uc_lists.routes [--only <content> ...]

Reads the experiment's derived tables, the benchmarks' truth (Ensembl's tables and history through the harness; the
committees' current files), HGNC's dated sets of the authority experiment's store (`<experiments>/authority_record/raw/`)
and the survey's records of each series' date (`<experiments>/survey/records/`).

The routes (docs/experiments/uc_lists.md, "The routes"); the answer of each is a set of gene ids at the target
release (`target.py`):

- `exact_target`: the token is a name of genes in the target release's annotation (GENCODE's release of it, as a
  current atlas shows its genes) or a gene's id: the join of the list to a current table by its strings;
- `committee`: the committee's updater (`committee.py`), then the entry's own Ensembl gene id;
- `updater_target`: the committee's updater, then the updated symbol joined as `exact_target` (a token the updater does
  not know is kept as it is);
- `two_line`: a token that is an Ensembl gene id joined by id; every other token by `updater_target`;
- `table_<which>`: the release-aware reading: the token read in the annotation of one release (its id where the token
  is one, else the genes it names there: GENCODE's GTF of the release where the store holds it, which names the genes
  Ensembl's own GTF leaves unnamed from 98 on, else Ensembl's table), each gene carried to the target by Ensembl's
  gene-level record walked (the harness's history reader; a gene listed at the target stays itself); `<which>` is
  `right` (r*, the reference's release: the band's last, or where the band reaches 98 its last release with a GENCODE
  file), `before` and `after` (the releases just outside the reference's band), `hand` (the release found by hand: the
  latest release with the largest count of the list's named tokens among its names);
- `table_right_join`: the token read at r* and kept where its gene is listed at the target (no walk);
- `table_right_tiers`: the token read at r*, each gene carried by the gene-level record, and where that names no gene
  by the transcript- and translation-level record (the record's first two tiers, all that Ensembl records).

The truth at the target (`truth.tsv.gz`): the reference's gene id (T1) where the target release lists it (`alive`); for
a retired id Ensembl's record in three tiers: the gene-level record walked from r* to the target (`gene_record`), else
the transcript- and translation-level record (`subgene_record`: the gene's transcripts and proteins at r* walked
through the target's core's events to the genes of the target that hold them), else `none` (the record gives no
successor). Beside it, the committees' reading (T2): HGNC's dated set of the deposit's date read for the token
(approved symbol there, its Ensembl id there); MGI's current reports for mouse (MGI keeps no dated set in the store).

Writes `derived/routes/<content>.tsv.gz` (row, token, route, release_read, answer, status) and
`derived/routes/<content>.truth.tsv.gz`, and `derived/routes/releases.tsv` (per deposit: r*, the band, the releases
before and after, the release found by hand with its count and the counts at r*).
"""
import argparse
import collections
import json
import os
import re

from idtrack_reproducibility.experiments.uc_lists import committee as C
from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.experiments.uc_lists.tables import FIRST, LAST, Tables
from idtrack_reproducibility.target import TARGET

ENS = re.compile(r"^ENS[A-Z]*G\d{11}$")
ROUTE_SOURCES = {
    "exact_target": ("ensembl",), "committee": ("committee",),
    # the committee's updater on every token, an unknown one kept as it is, then the join to the target's table
    "updater_target": ("committee",),
    # an Ensembl gene id by id, every other token through the updater: one source per kind of token
    "two_line": ("ensembl", "committee"),
    **{f"table_{w}": ("ensembl",) for w in ("right", "right_join", "right_tiers", "before", "after", "hand")},
    # the step `endtoend`: the token joined to the names of the portal's pinned gene reference
    "exact_pin": ("portal",),
}
"""The sources each route draws its answers from (`experiments/composed.py`): `two_line` is composed."""


def status_of(ans):
    return "one" if len(ans) == 1 else ("several" if ans else "none")


class Reader:
    """Reading tokens in Ensembl's tables of one organism, and carrying genes to the target by the record."""

    def __init__(self, organism, history=None):
        self.T = Tables(organism)
        self.H = history
        self._walk = {}
        self._label_target = None

    def label_target(self):
        """{label: genes} of the target release: GENCODE's names where its GTF of the target is in the store (the names
        a current
        atlas or portal shows), else Ensembl's; every gene also by its id."""
        if self._label_target is None:
            lab = collections.defaultdict(set)
            b = self.T.bit(TARGET)
            gc = self.T.gencode(TARGET)
            if gc is not None:
                for n, gs in gc.items():
                    lab[n] |= gs
            else:
                for (g, n), m in self.T.pair_mask.items():
                    if m & b:
                        lab[n].add(g)
            for g, m in self.T.gene_mask.items():
                if m & b:
                    lab[g].add(g)
            self._label_target = lab
        return self._label_target

    def at(self, token, release):
        """The genes a token names in the annotation of a release (its id where it is one): GENCODE's GTF where the
        store holds the one of that release, else Ensembl's table on the primary assembly (the GTF a reader downloads;
        GENCODE's files hold the primary assembly too)."""
        if ENS.match(token):
            return {token} if self.T.has(token, release) else set()
        gc = self.T.gencode(release)
        if gc is not None:
            return set(gc.get(token, ()))
        return set(self.T.genes_named(token, release, primary=True))

    def carry(self, gid, release):
        """{genes at the target}: a gene listed at the target stays itself; else Ensembl's gene-level record walked
        from `release`."""
        if self.T.has(gid, TARGET):
            return {gid}
        key = (gid, release)
        if key not in self._walk:
            self._walk[key] = set(self.H.walk_series(gid, release, [TARGET], strict=False)[TARGET]) if self.H else set()
        return self._walk[key]

    def read(self, token, release, walk=True):
        out = set()
        for g in self.at(token, release):
            out |= self.carry(g, release) if walk else ({g} if self.T.has(g, TARGET) else set())
        return out


def hand_release(tokens, T, clone):
    """(release, count, counts): the latest release with the largest count of the list's named tokens among its names."""
    named = [t for t in dict.fromkeys(tokens) if t and not ENS.match(t) and not any(c.match(t) for c in clone)]
    masks = []
    for t in named:
        m = 0
        for _, gm in T.by_name.get(t, ()):
            m |= gm
        masks.append(m)
    counts = {r: sum(1 for m in masks if m & T.bit(r)) for r in range(FIRST, LAST + 1)}
    best = max(counts.values())
    return max(r for r, c in counts.items() if c == best), best, counts


def series_dates(survey):
    out = {}
    for p in ("records/pilot_series.jsonl", "records/census/series.jsonl"):
        with open(os.path.join(survey, p)) as fh:
            for raw in fh:
                if raw.strip():
                    r = json.loads(raw)
                    out[r["accession"]] = r.get("pdat", "")
    return out


def subgene(organism, T):
    from idtrack_reproducibility.experiments.portal import truth as PT
    return PT.SubGeneRecord(organism, T), PT.tx_tables


def build(only=None):
    truth, authority, survey = D.truth(), D.other("authority_record", "raw"), D.other("survey")
    des = D.design()
    clone = [re.compile(c) for c in des["routes"]["clone_name"]]
    deposits = D.read_tsv(D.derived("reference", "deposits.tsv"))
    dates = series_dates(survey)
    archives = C.hgnc_archives(authority)
    out = D.derived("routes")
    rel_rows = []
    for org in D.ORGANISMS:
        mine = [d for d in deposits if d["organism"] == org and (not only or d["content"] in only)]
        if not mine:
            continue
        from idtrack_reproducibility.harness.make_queries import Truth
        H = Truth(org, TARGET)
        Rd = Reader(org, H)
        upd = C.current(truth, org)
        sub, tx_tables = subgene(org, H)
        lab = Rd.label_target()
        tx_cache = {}

        def txt(release):
            if release not in tx_cache:
                tx_cache[release] = tx_tables(org, release)
            return tx_cache[release]

        sub_cache = {}

        def subgene_successors(g, release):
            """The genes of the target that hold, by the transcript- and translation-level record walked from
            `release`, a
            transcript or protein of gene g (the record's second tier)."""
            if (g, release) not in sub_cache:
                _, _, gt, gp = txt(release)
                n_t2g, n_p2g, _, _ = txt(TARGET)
                got = set()
                for kind, ids, to_gene in (("transcript", gt.get(g, ()), n_t2g), ("translation", gp.get(g, ()), n_p2g)):
                    for x in sub.walk(kind, ids, release, TARGET):
                        y = to_gene.get(x)
                        if y and y != g and Rd.T.has(y, TARGET):
                            got.add(y)
                sub_cache[(g, release)] = got
            return sub_cache[(g, release)]

        dated_cache = {}
        for d in mine:
            content = d["content"]
            trows = D.read_tsv(D.derived("reference", "rows", f"{content}.tsv.gz"))
            tokens = [r["token"] for r in trows]
            band = [int(x) for x in d["band"].split()]
            # the release read as "the right one": the band's last release, or where the band reaches 98 the last of
            # its releases whose GENCODE file the store holds (the fuller annotation file of the same gene set)
            with_gc = [r for r in band if r >= 98 and Rd.T.has_gencode(r)]
            rstar = (max(with_gc) if with_gc else max(band)) if band else None
            hand, hand_n, counts = hand_release(tokens, Rd.T, clone)
            before = int(d["band_lo"]) - 1 if d["band_lo"] and int(d["band_lo"]) > FIRST else None
            after = int(d["band_hi"]) + 1 if d["band_hi"] and int(d["band_hi"]) < LAST else None
            reads = {"right": rstar, "before": before, "after": after, "hand": hand}
            date = min((dates.get(s, "") for s in d["series"].split()), default="")
            arch = C.archive_at(archives, date) if org == "homo_sapiens" and date and archives else None
            if arch:
                if arch[1] not in dated_cache:
                    dated_cache[arch[1]] = C.hgnc(arch[1])
                t2 = dated_cache[arch[1]]
            else:
                t2 = upd
            rel_rows.append(dict(content=content, organism=org, series=d["series"], fold=d["fold"], r_star=rstar or "",
                                 annotation_right=("gencode" if rstar and Rd.T.has_gencode(rstar) else "ensembl"),
                                 band=d["band"], before=before or "", after=after or "", hand=hand, hand_count=hand_n,
                                 count_at_r_star=counts.get(rstar, "") if rstar else "",
                                 deposit_date=date, t2_source=(f"hgnc_{arch[0]}_{arch[2]}" if arch else
                                                               ("mgi_current" if org == "mus_musculus" else "hgnc_current"))))
            rows, truth_rows = [], []
            for tr in trows:
                i, t = tr["row"], tr["token"]
                ans = {}
                ans["exact_target"] = (TARGET, set(lab.get(t, ())))
                sym, cid, how = upd.update(t)
                ens = upd.ensembl(cid) if cid else ""
                ans["committee"] = (TARGET, {ens} if ens and Rd.T.has(ens, TARGET) else ({ens} if ens else set()))
                ans["updater_target"] = (TARGET, set(lab.get(sym or t, ())))
                ans["two_line"] = (TARGET, ({t} if Rd.T.has(t, TARGET) else set()) if ENS.match(t)
                                   else ans["updater_target"][1])
                for which, r in reads.items():
                    if r:
                        ans[f"table_{which}"] = (r, Rd.read(t, r))
                if rstar:
                    ans["table_right_join"] = (rstar, Rd.read(t, rstar, walk=False))
                    tiers = set()
                    for g0 in Rd.at(t, rstar):
                        got0 = Rd.carry(g0, rstar)
                        tiers |= got0 if got0 else subgene_successors(g0, rstar)
                    ans["table_right_tiers"] = (rstar, tiers)
                for route, (r, a) in ans.items():
                    rows.append(dict(row=i, token=t, route=route, release_read=r, answer=" ".join(sorted(a)),
                                     status=status_of(a),
                                     detail=how if route in ("committee", "updater_target", "two_line") else ""))
                # the truth at the target
                g, st = tr["truth_id"], tr["truth_status"]
                cls, t_target, tier_how = st, "", ""
                if st == "one" and not rstar:  # a published table judged by its authors' id: NCBI's link of today
                    cls, t_target = ("alive", g) if Rd.T.has(g, TARGET) else ("not_at_target", "")
                if st == "one" and rstar:
                    if Rd.T.has(g, TARGET):
                        cls, t_target = "alive", g
                    else:
                        walked = Rd.carry(g, rstar)
                        if walked:
                            cls, t_target = "gene_record", " ".join(sorted(walked))
                        else:
                            t2g, p2g, gt, gp = txt(rstar)
                            n_t2g, n_p2g, _, _ = txt(TARGET)
                            got, how2 = set(), set()
                            for kind, ids, to_gene in (("transcript", gt.get(g, ()), n_t2g), ("translation", gp.get(g, ()), n_p2g)):
                                for x in sub.walk(kind, ids, rstar, TARGET):
                                    y = to_gene.get(x)
                                    if y and y != g and Rd.T.has(y, TARGET):
                                        got.add(y)
                                        how2.add(kind)
                            cls, t_target, tier_how = (
                                ("subgene_record", " ".join(sorted(got)), "+".join(sorted(how2))) if got
                                else ("none", "", ""))
                s2, c2, h2 = t2.update(t) if t2 is not upd or org == "mus_musculus" else (sym, cid, how)
                if arch and h2 != "approved":
                    s2, c2, h2 = "", "", "not_approved_at_date"
                e2 = t2.ensembl(c2) if c2 else ""
                truth_rows.append(dict(row=i, token=t, truth_status=st, truth_id=g, truth_class=cls,
                                       truth_target=t_target,
                                       tier_how=tier_how, biotype=Rd.T.genes.get(g, {}).get("biotype", "") if g else "",
                                       t2_symbol=s2, t2_id=c2, t2_how=h2, t2_ensembl=e2,
                                       t2_agrees=("" if not (g and e2) else int(e2 == g))))
            D.write_tsv(os.path.join(out, f"{content}.tsv.gz"), rows,
                        ["row", "token", "route", "release_read", "answer", "status", "detail"])
            D.write_tsv(os.path.join(out, f"{content}.truth.tsv.gz"), truth_rows)
            print(org, content[:12], d["series"], len(trows), "r*", rstar, "hand", hand, flush=True)
    if not only:
        D.write_tsv(os.path.join(out, "releases.tsv"), rel_rows)
    return out


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    print(build(a.only))


if __name__ == "__main__":
    main()
