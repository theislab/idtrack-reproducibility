"""Truth T1, the row's identity: for every symbol-only deposit of the frame, the reference list of the library that holds
its rows, and through it each row's gene id; the reference's release by the pairs of id and name it shares with each
release's table (design.toml, [reference]; no graph, no IDTrack).

    python -m idtrack_reproducibility.experiments.uc_lists.reference

Reads `derived/frame/` and `derived/tables/<organism>/`; writes `derived/reference/`:

- `deposits.tsv`: one row per distinct symbol-only content: its lists and series, fold (sealed when any of its series
  is), rows, distinct tokens, the
  chosen reference (content, series, mode `order` or `set`, share held, rows of the reference not used), the
  reference's dating by pairs (best count, band of releases, r*), rows decided, `several`, `not_held`;
- `candidates.tsv`: every candidate reference that holds at least half of a deposit's distinct tokens, with its share
  (the instrument's own record of how the choice was made);
- `rows/<content>.tsv.gz`: row, token, read_as (the token after the suffix rule), truth_id (the reference's gene id),
  truth_status (`one`, `several`: the reference gives the token to more than one gene and the order cannot decide,
  `not_held`).
"""
import argparse
import collections
import os
import re

from idtrack_reproducibility.experiments import fold as FO
from idtrack_reproducibility.experiments.uc_lists import design as D
from idtrack_reproducibility.experiments.uc_lists.tables import FIRST, LAST, Tables


def load_rows(content, where="frame"):
    """The rows of a list (`derived/<where>/rows/<content>.tsv.gz`: the frame's, the vendor's or the published table's)."""
    return [(r["gene_id"], r["symbol"]) for r in D.read_tsv(D.derived(where, "rows", f"{content}.tsv.gz"))]


def suffix_stem(token, held, dup, patterns):
    """The stem of a token made unique by a suffix (design.toml, [reference] suffix rule), else the token."""
    if token in held:
        return token
    for rx in patterns:
        m = rx.match(token)
        if m and m.group(1) in dup:
            return m.group(1)
    return token


def ordered_assign(tokens, ref_syms, dup, patterns, held):
    """Each token's row in the reference when the tokens are an ordered subsequence of the reference's symbols, else
    None. Greedy earliest matching decides existence; a token whose symbol the reference carries on several rows is
    placed only when the deposit holds the symbol as often as the reference does (then the order places each). A token
    the reference does not hold gets None."""
    pos, out, j = [], [], 0
    n = len(ref_syms)
    stems = [suffix_stem(t, held, dup, patterns) for t in tokens]
    for s in stems:
        if s not in held:  # a token the reference lacks: `not_held`, the order is read on the others
            pos.append(None)
            continue
        while j < n and ref_syms[j] != s:
            j += 1
        if j == n:
            return None, stems
        pos.append(j)
        j += 1
    ref_count = collections.Counter(ref_syms)
    dep_count = collections.Counter(s for s in stems if s in held)
    for s, p in zip(stems, pos):
        out.append(None if p is None else (p if ref_count[s] == 1 or dep_count[s] == ref_count[s] else -1))
    return out, stems


def pair_dating(rows, T, clone):
    """(best, band, counts): the count of the reference's pairs (id, name) at each release, named non-clone pairs only."""
    pairs = [(g, s) for g, s in dict.fromkeys(rows) if g and s and s != g and not any(c.match(s) for c in clone)]
    counts = {}
    masks = [T.pair_mask.get(p, 0) for p in pairs]
    for r in range(FIRST, LAST + 1):
        b = T.bit(r)
        counts[r] = sum(1 for m in masks if m & b)
    best = max(counts.values()) if counts else 0
    band = [r for r in counts if counts[r] == best and best]
    return best, band, counts, len(pairs)


def build():
    des = D.design()
    patterns = [re.compile(p) for p in des["reference"]["suffix_patterns"]]
    clone = [re.compile(c) for c in des["routes"]["clone_name"]]
    min_share = des["reference"]["min_share"]
    lists = D.read_tsv(D.derived("frame", "lists.tsv"))
    out = D.derived("reference")
    os.makedirs(os.path.join(out, "rows"), exist_ok=True)
    deposits, cand_rows = [], []
    for org in D.ORGANISMS:
        T = Tables(org)
        lib = {}
        for r in lists:
            if r["organism"] == org and r["reference"] == "1" and r["content"] not in lib:
                lib[r["content"]] = dict(series=r["series"], path=r["path"])
        lib_rows = {c: load_rows(c) for c in lib}
        lib_syms = {c: [s for _, s in rows] for c, rows in lib_rows.items()}
        lib_set = {c: set(s) for c, s in lib_syms.items()}
        lib_dup = {c: {s for s, k in collections.Counter(v).items() if k > 1} for c, v in lib_syms.items()}
        by_content = collections.defaultdict(list)
        for r in lists:
            if r["organism"] == org and r["symbol_only"] == "1":
                by_content[r["content"]].append(r)
        for content, members in sorted(by_content.items()):
            rows = load_rows(content)
            tokens = [s for _, s in rows]
            distinct = list(dict.fromkeys(tokens))
            series = sorted({m["series"] for m in members})
            scored = []
            for c in lib:
                held = lib_set[c]
                stems = {suffix_stem(t, held, lib_dup[c], patterns) for t in distinct}
                share = sum(1 for t in stems if t in held) / max(1, len(stems))
                if share >= 0.5:
                    scored.append((share, c))
            scored.sort(key=lambda x: (-x[0], len(lib_syms[x[1]]), x[1]))
            for share, c in scored[:50]:
                cand_rows.append(dict(content=content, candidate=c, candidate_series=lib[c]["series"],
                                      share=round(share, 6), candidate_rows=len(lib_syms[c])))
            chosen, mode, assign, stems = None, "", None, tokens
            ok = [(s, c) for s, c in scored if s >= min_share]
            ordered = []
            for s, c in ok:
                a, st = ordered_assign(tokens, lib_syms[c], lib_dup[c], patterns, lib_set[c])
                if a is not None:
                    ordered.append((len(lib_syms[c]) - len(tokens), c, a, st))
            if ordered:
                ordered.sort(key=lambda x: (x[0], x[1]))
                _, chosen, assign, stems = ordered[0]
                mode = "order"
            elif ok:
                ok.sort(key=lambda x: (-x[0], len(lib_syms[x[1]]) - len(distinct), x[1]))
                chosen = ok[0][1]
                mode = "set"
            truth_rows = []
            if chosen:
                ref = lib_rows[chosen]
                by_sym = collections.defaultdict(set)
                for g, s in ref:
                    by_sym[s].add(g)
                if mode == "set":
                    stems = [suffix_stem(t, lib_set[chosen], lib_dup[chosen], patterns) for t in tokens]
                for i, (t, s) in enumerate(zip(tokens, stems)):
                    if mode == "order":
                        p = assign[i]
                        st, gid = ("not_held", "") if p is None else (("one", ref[p][0]) if p >= 0 else ("several", ""))
                    else:
                        gs = by_sym.get(s, set())
                        st, gid = ("one", next(iter(gs))) if len(gs) == 1 else (("several", "") if gs else ("not_held", ""))
                    truth_rows.append(dict(row=i, token=t, read_as=s, truth_id=gid, truth_status=st))
                best, band, counts, npairs = pair_dating(ref, T, clone)
            else:
                truth_rows = [dict(row=i, token=t, read_as=t, truth_id="", truth_status="no_reference")
                              for i, t in enumerate(tokens)]
                best, band, npairs = 0, [], 0
            D.write_tsv(os.path.join(out, "rows", f"{content}.tsv.gz"), truth_rows,
                        ["row", "token", "read_as", "truth_id", "truth_status"])
            st = collections.Counter(r["truth_status"] for r in truth_rows)
            deposits.append(dict(
                content=content, input="deposit", organism=org, series=" ".join(series), lists=len(members),
                paths=" ".join(m["path"] for m in members[:3]) + (" ..." if len(members) > 3 else ""),
                fold=FO.of_units(series),
                rows=len(tokens), distinct=len(distinct), best_share=round(scored[0][0], 6) if scored else 0,
                candidates_at_min=len(ok), reference=chosen or "", reference_series=lib[chosen]["series"] if chosen else "",
                reference_rows=len(lib_syms[chosen]) if chosen else "", mode=mode,
                reference_pairs=npairs, pairs_best=best, band=" ".join(map(str, band)),
                band_lo=min(band) if band else "", band_hi=max(band) if band else "",
                r_star=max(band) if band else "", one=st["one"], several=st["several"], not_held=st["not_held"],
                no_reference=st["no_reference"]))
            print(org, content[:12], series, mode, chosen[:12] if chosen else None, band[:1], band[-1:], dict(st),
                  flush=True)
        # the vendor's lists stripped of their ids (vendor.py): each row's own id is its truth
        vpath = D.derived("vendor", "lists.tsv")
        for v in (D.read_tsv(vpath) if os.path.exists(vpath) else []):
            if v["organism"] != org:
                continue
            ref = load_rows(v["content"], "vendor")
            D.write_tsv(os.path.join(out, "rows", f"{v['content']}.tsv.gz"),
                        (dict(row=i, token=sym, read_as=sym, truth_id=g, truth_status="one") for i, (g, sym) in enumerate(ref)),
                        ["row", "token", "read_as", "truth_id", "truth_status"])
            best, band, counts, npairs = pair_dating(ref, T, clone)
            deposits.append(dict(content=v["content"], input=f"vendor_{v['kind']}", organism=org, series=v["name"],
                                 lists=1, paths=v["address"], fold=v["fold"], rows=len(ref),
                                 distinct=len(set(s for _, s in ref)), best_share=1, candidates_at_min=1,
                                 reference=v["content"], reference_series=v["name"], reference_rows=len(ref), mode="own",
                                 reference_pairs=npairs, pairs_best=best, band=" ".join(map(str, band)),
                                 band_lo=min(band) if band else "", band_hi=max(band) if band else "",
                                 r_star=max(band) if band else "", one=len(ref), several=0, not_held=0, no_reference=0))
            print(org, v["name"], band[:1], band[-1:], flush=True)
        # a names-only published table (published.py): the authors' second identifier, through NCBI's link, is the truth
        ppath = D.derived("published", "lists.tsv")
        for v in (D.read_tsv(ppath) if os.path.exists(ppath) else []):
            if v["organism"] != org:
                continue
            ref = load_rows(v["content"], "published")
            D.write_tsv(os.path.join(out, "rows", f"{v['content']}.tsv.gz"),
                        (dict(row=i, token=sym, read_as=sym, truth_id=g, truth_status="one" if g else "no_reference")
                         for i, (g, sym) in enumerate(ref)), ["row", "token", "read_as", "truth_id", "truth_status"])
            deposits.append(dict(content=v["content"], input="published", organism=org, series=v["name"], lists=1,
                                 paths=v["address"], fold=v["fold"], rows=len(ref), distinct=len(set(s for _, s in ref)),
                                 best_share="", candidates_at_min="", reference="", reference_series="",
                                 reference_rows="", mode="authors_id", reference_pairs="", pairs_best="", band="",
                                 band_lo="", band_hi="", r_star="", one=sum(1 for g, _ in ref if g), several=0, not_held=0,
                                 no_reference=sum(1 for g, _ in ref if not g)))
    D.write_tsv(os.path.join(out, "deposits.tsv"), deposits)
    D.write_tsv(os.path.join(out, "candidates.tsv"), cand_rows)
    return out


def main(argv=None):
    import argparse as _a
    ap = _a.ArgumentParser(description=__doc__.split("\n")[0])
    a = ap.parse_args(argv)
    print(build())


if __name__ == "__main__":
    main()
