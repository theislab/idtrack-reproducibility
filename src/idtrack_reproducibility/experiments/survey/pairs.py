"""Two deposits' lists compared by their own two columns, with no tool (docs/experiments/survey.md, "Two lists, no
tool").

For a pair of distinct lists of one organism, both with an id and a symbol column, the older list A (by the best
release of its ids; the dating orders the pair and stratifies the sample, nothing else of IDTrack is used) and the
newer B:

- **one symbol, two ids**: the symbols present in both lists whose ids differ (as sets: a symbol written on two rows
  has two ids); a **provable swap** when an id A gives that symbol is present in B under another symbol (not the same
  symbol made unique by a tool, `GENE.1`): the same id, in both lists, carries different symbols, so a join by symbol
  puts one gene's rows on another;
- **what a join loses**: a join by id (A's rows whose id is not in B), by symbol (A's rows whose symbol is not in B;
  and A's rows joined to a row of B of another id: wrong), by id then symbol (by id, then the rows left by symbol: those
  joined to another id, and those left over); each split by whether the row's symbol is named or a placeholder, and the
  wrong joins by whether they are provable swaps.

A **placeholder** (`PLACEHOLDER`) is a name that no naming authority gave a gene: an identifier of the gene itself
(an Ensembl id), a sequence accession with its version (`AC012345.1`), a clone-based name (`RP11-34P13.7`,
`CTD-2201I18.1`, `XXbac-B461K10.4`), NCBI's `LOC` and a number, MGI's provisional `Gm` and a number, a RIKEN clone name
(`0610005C13Rik`). Every other name is a named gene.

The sample (`sample_pairs`): for each organism, pairs of lists of different series, stratified by the distance between
their best releases (`STRATA`), `PER_STRATUM` drawn by the seed in each; and every pair among the shared reference
lists (a list whose (id, symbol) content is found in at least `SHARED` series: a reference package many deposits used).
"""
import collections
import itertools
import random
import re

SEED = 20261202
STRATA = ((0, 0), (1, 4), (5, 9), (10, 19), (20, 200))
PER_STRATUM = 300
SHARED = 3
PLACEHOLDER = re.compile(r"^(?:ENS[A-Z]*G\d{11}(?:\.\d+)?|[A-Z]{1,2}\d{5,6}\.\d+|[A-Za-z]{2,6}\d*-\d+[A-Z]\d+\.\d+|"
                         r"LOC\d+|Gm\d+|\d{7}[A-Z]\d{2}Rik|[A-Z]\d{6}[A-Z]\d{2}Rik)$")


def placeholder(symbol):
    return bool(PLACEHOLDER.match(symbol or ""))


def maps(pairs):
    by_sym, by_id = collections.defaultdict(set), collections.defaultdict(set)
    for i, s in pairs:
        by_sym[s].add(i)
        by_id[i].add(s)
    return by_sym, by_id


UNIQUE = re.compile(r"^(.+)[.-]\d{1,2}$")


def unique_variant(name, of):
    """`name` is `of` made unique by a tool (`of.1`, `of-1`): one list's own disambiguation, not another gene's name."""
    m = UNIQUE.match(name)
    return bool(m) and m.group(1) == of


def compare(a_pairs, b_pairs):
    """The counts of one pair of lists (module docstring); A is the older."""
    a_sym, a_id = maps(a_pairs)
    b_sym, b_id = maps(b_pairs)
    out = collections.Counter()
    examples = collections.defaultdict(list)
    for s in set(a_sym) & set(b_sym):
        if a_sym[s] != b_sym[s]:
            swap = any(i in b_id and s not in b_id[i] and not any(unique_variant(t, s) for t in b_id[i])
                       for i in a_sym[s])
            key = f"symbol_two_ids_{'swap' if swap else 'other'}_{'placeholder' if placeholder(s) else 'named'}"
            out[key] += 1
            if len(examples[key]) < 5:
                examples[key].append([s, sorted(a_sym[s]), sorted(b_sym[s])])
    out["symbols_both"] = len(set(a_sym) & set(b_sym))
    for i, s in a_pairs:
        kind = "placeholder" if placeholder(s) else "named"
        out[f"rows_{kind}"] += 1
        # by id
        if i not in b_id:
            out[f"by_id_lost_{kind}"] += 1
        # by symbol
        if s not in b_sym:
            out[f"by_symbol_lost_{kind}"] += 1
        elif i not in b_sym[s]:
            swap = i in b_id and s not in b_id[i] and not any(unique_variant(t, s) for t in b_id[i])
            out[f"by_symbol_wrong_{'swap' if swap else 'other'}_{kind}"] += 1
        # by id, then symbol
        if i not in b_id:
            if s in b_sym:
                swap = False  # the id is not in B, so it is not in B under another symbol
                out[f"by_id_then_symbol_other_id_{kind}"] += 1
            else:
                out[f"by_id_then_symbol_lost_{kind}"] += 1
    return dict(out), dict(examples)


def sample_pairs(lists, seed=SEED):
    """lists: [dict(key, organism, series, best, shared)] (one per distinct list content). [(stratum, a, b)]."""
    rng = random.Random(seed)
    out = []
    by_org = collections.defaultdict(list)
    for x in lists:
        by_org[x["organism"]].append(x)
    for org, xs in sorted(by_org.items()):
        xs = sorted(xs, key=lambda x: x["key"])
        strata = collections.defaultdict(list)
        n = len(xs)
        # every pair is too many for large organisms: draw candidate pairs, then fill each stratum
        tries = min(n * (n - 1) // 2, 200 * PER_STRATUM * len(STRATA))
        seen = set()
        for _ in range(tries):
            i, j = rng.randrange(n), rng.randrange(n)
            if i == j or (min(i, j), max(i, j)) in seen:
                continue
            seen.add((min(i, j), max(i, j)))
            a, b = xs[i], xs[j]
            if a["series"] & b["series"]:
                continue  # lists of one series: not two deposits
            d = abs(a["best"] - b["best"])
            for lo, hi in STRATA:
                if lo <= d <= hi and len(strata[(lo, hi)]) < PER_STRATUM:
                    strata[(lo, hi)].append((a, b))
        for st, ps in sorted(strata.items()):
            out.extend((f"{org}:{st[0]}-{st[1]}", *sorted(p, key=lambda x: (x["best"], x["key"]))) for p in ps)
        shared = [x for x in xs if x["shared"]]
        for a, b in itertools.combinations(sorted(shared, key=lambda x: (x["best"], x["key"])), 2):
            out.append((f"{org}:shared", a, b))
    return out
