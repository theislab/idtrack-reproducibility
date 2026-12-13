"""Recompute the stated numbers of the experiment `tools` (human, old ids, sealed half) from the lowest stored level,
written from the words of docs/experiments/tools.md and docs/fold.md; nothing of the benchmark's package is imported.

For every line of family G's published sets and every route (the walk of Ensembl's gene events, the converter's two
readings of them, Ensembl REST asked once and followed, Geneslator's database read three ways, IDTrack 0.2.0's stored
answers recorded and inferred in the views `best` and `all`, and the empty answer), this script's own rule gives a
verdict by the exact and the lenient test; lineages come from its own union-find over the gene events of core 115 and
the half from its own salted hash. It then prints and stores the shares, the bootstrap intervals over lineages and the
paired margins of the sealed half.

Usage: python tools_recompute.py   (in the group's output folder; run.py's step)

Reads, from the data root (common.DATA):
  - families/g/queries/homo_sapiens/g_a1_v1.jsonl.gz, g_astar_v1.jsonl.gz: the questions and their truth;
  - families/g/likeforlike/homo_sapiens/release_116.parquet: the rule of equal truth as stored, checked here against
    this script's own walk to 115 and to 116;
  - truth/homo_sapiens/core/*_core_115_*, *_core_116_* (stable_id_event, mapping_session) and
    truth/homo_sapiens/gtf/genes_115.tsv.gz, genes_116.tsv.gz;
  - families/g/raw/ensembl_rest/116/homo_sapiens/ and experiments/tools/raw/ensembl_rest/116/homo_sapiens/: Ensembl
    REST's stored responses (index.jsonl and the bodies);
  - experiments/tools/runs/idtrack_0.2.0_{recorded,inferred}/homo_sapiens/answers/shard_0_of_1.0.parquet;
  - experiments/tools/raw/geneslator/2026.11/org.Hsapiens.db.sqlite (opened read only).
Writes, in the output folder (common.out_folder("tools")): out/tools_lines.parquet (one row per line and route, with
this script's verdicts) and out/tools_recomputed.json.
"""
import collections
import csv
import gzip
import hashlib
import json
import os
import sqlite3
import sys

import numpy as np
import pandas as pd

from common import DATA, out_folder

D = str(DATA) + '/'
ORG = 'homo_sapiens'
OUT = str(out_folder('tools') / 'out') + '/'
os.makedirs(OUT, exist_ok=True)
TARGET, G_RELEASE = 116, 115
SALT = 'idtrack-fold-2026-11-30:'
SEEN = {'ENSG00000204628'}  # the unit experiments/seen.tsv lists for the experiment tools, copied from that file
SEED = 7919


def base(x):
    return x.split('.')[0] if x.startswith('ENS') else x


# ---------------- the lines ----------------
def load_lines():
    lines = {}
    for s in ('g_a1_v1', 'g_astar_v1'):
        with gzip.open(D + f'families/g/queries/{ORG}/{s}.jsonl.gz', 'rt') as fh:
            for l in fh:
                r = json.loads(l)
                r['set'] = s
                lines[r['qid']] = r
    return [r for r in lines.values() if r.get('tier') == 'web' and r.get('task') in ('a', 'b') and not r.get('excluded')]


# ---------------- Ensembl's record ----------------
def core(release):
    raw = D + f'truth/{ORG}/core/'
    name = [f for f in os.listdir(raw) if f.endswith('.stable_id_event.txt.gz') and f'_core_{release}_' in f][0][:-len('.stable_id_event.txt.gz')]
    sessions = {}
    with gzip.open(raw + name + '.mapping_session.txt.gz', 'rt') as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            sessions[int(f[0])] = (f[3], f[4], f[7])  # old release, new release, created
    ev = []
    with gzip.open(raw + name + '.stable_id_event.txt.gz', 'rt') as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if f[5] == 'gene':
                ev.append((None if f[0] == '\\N' else f[0], None if f[2] == '\\N' else f[2], int(f[4]), float(f[6])))
    return ev, sessions


def gtf_ids(rel):
    p = D + f'truth/{ORG}/gtf/genes_{rel}.tsv.gz'
    with gzip.open(p, 'rt') as fh:
        return {r['gene_id']: r for r in csv.DictReader(fh, delimiter='\t')}


def relnum(x):
    import re
    m = re.match(r'^(\d+)', str(x))
    return int(m.group(1)) if m else -1


class Record:
    """Ensembl's gene-level events of one core, walked release by release. A session old -> new is crossed between
    release old and old + 1 (every human session from release 47 on leads from o to o + 1; checked in main)."""

    def __init__(self, release):
        self.ev, self.sessions = core(release)
        self.succ = collections.defaultdict(lambda: collections.defaultdict(set))
        self.score = collections.defaultdict(lambda: collections.defaultdict(dict))
        for o, n, s, sc in self.ev:
            if o:
                self.succ[s][o].add(n)
                self.score[s][o][n] = max(sc, self.score[s][o].get(n, float('-inf')))
        self.eff = {s: relnum(v[0]) + 1 for s, v in self.sessions.items()}
        self.order = sorted(self.sessions, key=lambda s: (self.eff[s], self.sessions[s][2]))

    def between(self, a, b):
        return [s for s in self.order if a < self.eff[s] <= b]

    def walk(self, x, a, b, strict, present_b):
        fr = {x}
        for s in self.between(a, b):
            nxt = set()
            for y in fr:
                if y not in self.succ[s]:
                    nxt.add(y)
                    continue
                others = self.succ[s][y] - {None}
                keep = y in others
                if strict:
                    nxt |= {y} if keep else others
                else:
                    nxt |= others | ({y} if keep else set())
            fr = nxt
        return {y for y in fr if y in present_b}

    def best_branch(self, x, a, b, present_b):
        fr = {x}
        for s in self.between(a, b):
            nxt = set()
            for y in fr:
                row = self.score[s].get(y)
                if row is None:
                    nxt.add(y)
                    continue
                cand = {n: v for n, v in row.items() if n}
                if not cand:
                    continue
                top = max(cand.values())
                nxt |= {n for n, v in cand.items() if v == top}
            fr = nxt
        return {y for y in fr if y in present_b}


# ---------------- the fold ----------------
def lineage_units(ev115):
    parent = {}

    def find(x):
        r = x
        while parent.get(r, r) != r:
            r = parent[r]
        while parent.get(x, x) != r:
            parent[x], x = r, parent[x]
        return r
    for o, n, _, _ in ev115:
        if o and n and o != n:
            a, b = find(o), find(n)
            if a != b:
                parent[max(a, b)] = min(a, b)
    return find


def half(unit):
    return 'sealed' if int(hashlib.sha256((SALT + unit).encode()).hexdigest()[:8], 16) % 2 == 1 else 'open'


# ---------------- Ensembl REST's stored records ----------------
def rest_records():
    recs, asked = {}, set()
    for folder in (D + f'families/g/raw/ensembl_rest/116/{ORG}/', D + f'experiments/tools/raw/ensembl_rest/116/{ORG}/'):
        rows = []
        with open(folder + 'index.jsonl') as fh:
            for l in fh:
                try:
                    r = json.loads(l)
                except json.JSONDecodeError:
                    continue
                if str(r.get('endpoint', '')).split('@')[0] == 'archive/id':
                    rows.append(r)
        last = {}
        for r in rows:  # the last attempt of each request
            last[r['request_id']] = r
        for r in sorted(last.values(), key=lambda r: (r.get('asked_at') or '', r['request_id'])):
            if r.get('error') or int(r.get('http_status') or 0) >= 400:
                continue
            body = r.get('body')
            body = json.loads(body) if isinstance(body, str) else body
            for x in (body or {}).get('id') or []:
                asked.add(base(x))
            if not r.get('file'):
                continue
            doc = json.load(open(folder + r['file']))
            for x in doc if isinstance(doc, list) else []:
                if isinstance(x, dict) and x.get('id'):
                    recs[base(x['id'])] = x
    return recs, asked


def current(rec):
    return str(rec.get('is_current')) == '1'


def repl(rec):
    return [base(p['stable_id']) for p in rec.get('possible_replacement') or [] if p.get('stable_id')]


def rest_once(x, recs):
    rec = recs.get(x)
    if rec is None:
        return set()
    return {x} if current(rec) else set(repl(rec))


def rest_follow(x, recs):
    seen, frontier, cur = set(), {x}, set()
    while frontier:
        nxt = set()
        for y in frontier:
            seen.add(y)
            rec = recs.get(y)
            if rec is None:
                continue
            if current(rec):
                cur.add(y)
            else:
                nxt.update(p for p in repl(rec) if p not in seen)
        frontier = nxt
    return cur


# ---------------- Geneslator's database, three readings ----------------
def geneslator_tables():
    db = sqlite3.connect('file:' + D + 'experiments/tools/raw/geneslator/2026.11/org.Hsapiens.db.sqlite?mode=ro', uri=True)
    cur, old = collections.defaultdict(set), collections.defaultdict(set)
    cur_of, old_of = collections.defaultdict(set), collections.defaultdict(set)
    for i, v in db.execute('select _id, ENSEMBL from ensembl'):
        cur[v].add(i)
        cur_of[i].add(v)
    for i, v in db.execute('select _id, ENSEMBLOLD from ensemblOld'):
        old[v].add(i)
        old_of[i].add(v)
    return cur, old, cur_of, old_of


def geneslator_route(x, T):
    """The benchmark's reading as its document words it: keytypes ENSEMBL then ENSEMBLOLD, each against the columns
    ENSEMBL then ENSEMBLOLD, every value of the gene records that hold the key, the first that finds a value."""
    cur, old, cur_of, old_of = T
    for key in (cur, old):
        for col in (cur_of, old_of):
            got = set().union(*(col.get(i, set()) for i in key.get(x, set()))) if key.get(x) else set()
            if got:
                return got
    return set()


def geneslator_annotationdbi(x, T, echo):
    """AnnotationDbi's own select on the same file (checked with AnnotationDbi's mapIds in R on the same file): a key of the
    keytype ENSEMBL maps to itself alone in the column ENSEMBL; a key of ENSEMBLOLD to the current ids of its
    records. `echo`: whether an old id whose records hold no current id is answered with the old ids of its records
    (the benchmark's fall to the column ENSEMBLOLD) or with nothing."""
    cur, old, cur_of, old_of = T
    if x in cur:
        return {x}
    got = set().union(*(cur_of.get(i, set()) for i in old.get(x, set()))) if old.get(x) else set()
    if got or not echo:
        return got
    return set().union(*(old_of.get(i, set()) for i in old.get(x, set()))) if old.get(x) else set()


# ---------------- the verdicts ----------------
def overlaps(loc, g):
    return bool(g and g['seqname'] == loc['seqname'] and g['strand'] == loc['strand']
                and int(g['start']) <= int(loc['end']) and int(g['end']) >= int(loc['start']))


def place_verdict(q, got, places):
    """The place rule for a line without a successor: undetermined where every returned gene overlaps the query's
    place, wrong where one does not; 'projection' where the verdict needs a place put on the reference sequence
    through the assembly exceptions (not rebuilt here)."""
    loc = q['locus']
    if loc['assembly'] != 'GRCh38':
        m = q.get('locus_mapped')
        if not m or 'unmapped' in m:
            return 'undetermined'
        loc = m
    elif q.get('exceptions') and q.get('locus_projected'):
        loc = q['locus_projected']
    if loc.get('unplaced'):
        return 'undetermined'
    far, proj = False, False
    for t in got:
        g = places.get(t)
        if g is None:
            if q.get('core_places'):
                proj = True  # a gene of the core that the GTF lacks: not rebuilt here
                continue
            far = True
            continue
        if g.get('region') != 'primary' and q.get('exceptions'):
            proj = True
            continue
        if not overlaps(loc, g):
            far = True
    if far:
        return 'wrong_other'
    return 'projection' if proj else 'undetermined'


def line_verdict(q, got, places, exact=True):
    E = set(q.get('expect') or [])
    got = set(got)
    if q.get('open'):
        return 'undetermined'
    if exact:
        if got == E:
            return 'right'
    else:
        if (E and got and got <= E) or (not E and not got):
            return 'right'
    if not got:
        return 'wrong_nothing'
    if not E and q.get('locus'):
        return place_verdict(q, got, places)
    if got < E:
        return 'wrong_incomplete'
    if E and E < got:
        return 'wrong_more'
    return 'wrong_other'


def boot_ratio(df, num, reps=2000, seed=SEED):
    g = df.groupby('unit').agg(k=(num, 'sum'), n=(num, 'size'))
    m = g.to_numpy(float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(m), size=(reps, len(m)))
    s = m[idx].sum(axis=1)
    r = s[:, 0] / s[:, 1]
    return float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))


def boot_diff(df, a, b, reps=2000, seed=SEED):
    d = df.assign(d=df[a].astype(int) - df[b].astype(int))
    g = d.groupby('unit').agg(k=('d', 'sum'), n=('d', 'size'))
    m = g.to_numpy(float)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(m), size=(reps, len(m)))
    s = m[idx].sum(axis=1)
    r = s[:, 0] / s[:, 1]
    return float(d.d.mean()), float(np.percentile(r, 2.5)), float(np.percentile(r, 97.5))


def main():
    lines = load_lines()
    print('lines', len(lines), collections.Counter(q['task'] for q in lines))
    r116, r115 = Record(116), Record(115)
    odd = [(s, v) for s, v in r116.sessions.items() if relnum(v[0]) >= 47 and relnum(v[1]) != relnum(v[0]) + 1]
    print('sessions of 116 from release 47 on that do not lead from o to o + 1:', odd)
    g116, g115 = gtf_ids(116), gtf_ids(115)
    find = lineage_units(r115.ev)
    lf = pd.read_parquet(D + f'families/g/likeforlike/{ORG}/release_116.parquet')
    lf = dict(zip(lf.qid, lf['equal']))
    recs, asked = rest_records()
    print('REST records', len(recs), 'asked', len(asked))
    T = geneslator_tables()
    ans = {}
    for route in ('recorded', 'inferred'):
        a = pd.read_parquet(D + f'experiments/tools/runs/idtrack_0.2.0_{route}/{ORG}/answers/shard_0_of_1.0.parquet')
        print(route, 'answers', len(a), a.outcome.value_counts().to_dict())
        for qid, view, outcome, got in zip(a.qid, a['view'], a.outcome, a.got):
            ans[(route, qid, view)] = (outcome, {base(x) for x in (list(got) if got is not None else [])})
    rows = []
    my_lf_differs = 0
    for q in lines:
        x, a = base(q['id']), int(q['from_release'])
        unit = find(x)
        kept = bool(lf.get(q['qid'], False)) if q['to_release'] == G_RELEASE else True
        w116 = r116.walk(x, a, 116, True, g116) if a < 116 else ({x} if x in g116 else set())
        wide = r116.walk(x, a, 116, False, g116) if a < 116 else ({x} if x in g116 else set())
        # this script's own check of the rule of equal truth for an id: the walk to 115 and to 116 (strict and wide) agree
        w115 = r116.walk(x, a, 115, True, g115) if a < 115 else ({x} if x in g115 else set())
        wide115 = r116.walk(x, a, 115, False, g115) if a < 115 else ({x} if x in g115 else set())
        mine_equal = (w115 == w116) and (wide115 == wide)
        my_lf_differs += int(mine_equal != kept)
        got = {
            'walk': w116,
            'converter_all': wide,
            'converter_best': r116.best_branch(x, a, 116, g116) if a < 116 else ({x} if x in g116 else set()),
            'rest_one': rest_once(x, recs),
            'rest_followed': rest_follow(x, recs),
            'geneslator': geneslator_route(x, T),
            'geneslator_adbi_echo': geneslator_annotationdbi(x, T, True),
            'geneslator_adbi_noecho': geneslator_annotationdbi(x, T, False),
            'nothing': set(),
        }
        for route in ('recorded', 'inferred'):
            for view, name in (('best', f'idtrack_{route}'), ('all', f'idtrack_{route}_listing')):
                o, g = ans[(route, q['qid'], view)]
                got[name] = g if o == 'answer' else None
        for route, g in got.items():
            if g is None:
                v, vl = 'error', 'error'
            else:
                v, vl = line_verdict(q, g, g115), line_verdict(q, g, g115, exact=False)
            rows.append(dict(qid=q['qid'], task=q['task'], set=q['set'], stratum=q['stratum'], x=x, from_release=a,
                             unit=unit, fold=half(unit), kept=kept, n_expect=len(q.get('expect') or []),
                             cell=f"{q.get('era')}|{q.get('dist')}", route=route, got=','.join(sorted(g or [])),
                             verdict=v, lenient=vl, asked_rest=x in asked, walk_eq_expect=w116 == set(q.get('expect') or [])))
    df = pd.DataFrame(rows)
    df.to_parquet(OUT + 'tools_lines.parquet', index=False)
    print('lines where this script\'s own rule of equal truth differs from the stored one:', my_lf_differs)
    hist = df[(df.task == 'a') & df.kept]
    sealed = hist[(hist.fold == 'sealed') & ~hist.unit.isin(SEEN)]
    res = {}
    for route, g in sealed.groupby('route'):
        c = g.verdict.value_counts().to_dict()
        n = len(g)
        right = c.get('right', 0)
        lo, hi = boot_ratio(g.assign(r=(g.verdict == 'right').astype(int)), 'r')
        res[route] = dict(lines=n, units=g.unit.nunique(), **c, share=right / n, low=lo, high=hi,
                          right_lenient=int((g.lenient == 'right').sum()))
    wide = sealed.assign(r=sealed.verdict == 'right').pivot(index=['qid', 'unit'], columns='route', values='r').reset_index()
    for route in ('rest_followed', 'walk', 'converter_all', 'converter_best', 'geneslator', 'rest_one'):
        res[f'margin_idtrack_recorded_minus_{route}'] = boot_diff(wide, 'idtrack_recorded', route)
    both = hist[~((hist.fold == 'sealed') & hist.unit.isin(SEEN))]
    w = both.pivot(index='qid', columns='route', values='got')
    res['readings'] = dict(lines=len(w), followed_eq_walk=int((w.rest_followed == w.walk).sum()),
                           converter_all_eq_walk=int((w.converter_all == w.walk).sum()),
                           units=int(both.unit.nunique()))
    hist_all = df[(df.task == 'a') & df.kept]
    w2 = hist_all.pivot(index='qid', columns='route', values='got')
    res['readings_no_seen_rule'] = dict(lines=len(w2), followed_eq_walk=int((w2.rest_followed == w2.walk).sum()))
    json.dump(res, open(OUT + 'tools_recomputed.json', 'w'), indent=1)
    for k, v in res.items():
        print(k, v)


if __name__ == '__main__':
    main()
