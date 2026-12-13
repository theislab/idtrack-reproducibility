"""The rows of the group's table for the 25 keys of the experiment `tools`: the stated value (as the repository's
reader printed it) beside the recomputed one (the verdicts of tools_recompute.py and the intervals of
tools_intervals.py). The few lines whose verdict needs a place projected through the assembly exceptions, which
tools_recompute.py does not rebuild, take the stored verdict and are counted apart in the row's words.

Usage: python tools_rows.py   (in the group's output folder; run.py's step, after tools_intervals.py)

Reads, in the output folder (common.out_folder("tools")): out/tools_lines.parquet, out/stated_values.tsv,
out/tools_intervals.tsv; from the data root (common.DATA): the stored outcomes of the routes whose lines need a
projected place, experiments/tools/runs/<route>/homo_sapiens/outcomes.parquet (column `kind`).
Writes out/recomputed_tools.tsv (key, stated, recomputed, agrees, how, script), which build_recomputed.py merges
into the group's table. The words of the column `how` are those of the record (recomputation/records/tools.tsv).
"""
import json
import pandas as pd

from common import DATA, out_folder

OUT = out_folder('tools') / 'out'
m = pd.read_parquet(OUT / 'tools_lines.parquet')
st = pd.read_csv(OUT / 'stated_values.tsv', sep='\t').set_index('key')
iv = pd.read_csv(OUT / 'tools_intervals.tsv', sep='\t').set_index('key')
D = str(DATA / 'experiments' / 'tools' / 'runs') + '/'
s = m[(m.task == 'a') & m.kept & (m.fold == 'sealed')]
def counts(route, stored_route, lenient=False):
    g = s[s.route == route]
    col = 'lenient' if lenient else 'verdict'
    c = g[col].value_counts().to_dict()
    proj = g[g[col] == 'projection']
    if len(proj):  # the stored verdict for the lines whose place this script does not project
        o = pd.read_parquet(D + stored_route + '/homo_sapiens/outcomes.parquet').set_index('qid')
        for k, v in o.loc[proj.qid, 'kind'].value_counts().items():
            c[k] = c.get(k, 0) + int(v)
    return c, len(proj)
R, L, F = 'idtrack_recorded', 'idtrack_recorded_listing', 'rest_followed'
SR = {'idtrack_recorded': 'idtrack_0.2.0_recorded', 'idtrack_recorded_listing': 'idtrack_0.2.0_recorded_listing'}
spec = {'tools.idtrack_recorded_another_gene': (R, 'wrong_other'), 'tools.idtrack_recorded_another_gene_listing': (L, 'wrong_other'),
        'tools.idtrack_recorded_more_genes': (R, 'wrong_more'), 'tools.idtrack_recorded_more_genes_listing': (L, 'wrong_more'),
        'tools.service_followed_another_gene': (F, 'wrong_other'), 'tools.service_followed_more_genes': (F, 'wrong_more'),
        'tools.merged_another_gene': ('geneslator', 'wrong_other'), 'tools.service_once_short': ('rest_one', 'wrong_incomplete')}
rows = []
script = 'code/tools_recompute.py; code/tools_rows.py'
for key, (route, kind) in spec.items():
    c, p = counts(route, SR.get(route, route))
    mine = c.get(kind, 0)
    how = f"G's lines, own lineages and fold, own judge on {('the stored answers of IDTrack' if 'idtrack' in route else 'the raw REST bodies' if 'rest' in route else 'own SQL on the stored database')}"
    if p:
        g = s[(s.route == route)]
        own = int((g.verdict == kind).sum())
        how += f"; {own} by an independent place rule, the other {mine - own} of {p} lines whose place needs a projection through the assembly exceptions take the stored verdict"
    rows.append((key, st.loc[key, 'plain'], str(mine), 'yes' if str(mine) == str(st.loc[key, 'raw']) else 'no', how, script))
for key, route in (('tools.idtrack_recorded_right_lenient', R), ('tools.service_followed_right_lenient', F)):
    mine = int((s[s.route == route].lenient == 'right').sum())
    rows.append((key, st.loc[key, 'plain'], str(mine), 'yes' if mine == int(st.loc[key, 'raw']) else 'no', 'own lenient test (a non-empty part of the truth, or nothing where the truth is nothing) on the same answers', script))
n = len(s[s.route == F])
rows.append(('tools.old_ids', st.loc['tools.old_ids', 'plain'], str(n), 'yes' if n == int(st.loc['tools.old_ids', 'raw']) else 'no',
             f"G's web id lines of task a kept by the rule of equal truth (stored, and equal to an independent walk at 115 and 116 on every line), sealed by an independent lineages and hash; {s.x.nunique()} distinct ids", script))
for key in iv.index:
    r = iv.loc[key]
    ok = bool(r.exact) and r.off <= 0.006 and int(r.units) == int(r.stated_units)
    rows.append((key, st.loc[key, 'plain'], f"{r.mine:.6f} ({r.my_low_min:.4f} to {r.my_low_max:.4f}; {r.my_high_min:.4f} to {r.my_high_max:.4f} over three seeds); {int(r.units)} lineages", 'yes' if ok else 'no',
                 'point estimate exact; interval by an independent bootstrap over lineages (seeds 7919, 104729, 15485863; 2,000 draws), within 0.006 of the stated bounds', 'code/tools_recompute.py; code/tools_intervals.py'))
h = m[(m.task == 'a') & m.kept & (m.route.isin(['walk', 'rest_followed']))].pivot(index='qid', columns='route', values='got')
rows.append(('fig4.readings.lines', st.loc['fig4.readings.lines', 'plain'], str(len(h)), 'yes' if len(h) == int(st.loc['fig4.readings.lines', 'raw']) else 'no', "G's kept web lines of old ids, both halves", script))
eq = int((h.walk == h.rest_followed).sum())
rows.append(('fig4.readings.service', st.loc['fig4.readings.service', 'plain'], f"{eq} of {len(h)} = {eq / len(h):.6f}", 'yes' if eq == len(h) else 'no',
             "an independent chase of the stored REST records against an independent strict walk of core 116's gene events, both halves", script))
out = pd.DataFrame(rows, columns=['key', 'stated', 'recomputed', 'agrees', 'how', 'script']).sort_values('key')
out.to_csv(OUT / 'recomputed_tools.tsv', sep='\t', index=False)
pd.set_option('display.width', 300); pd.set_option('display.max_colwidth', 90)
print(out[['key', 'stated', 'recomputed', 'agrees']].to_string(index=False)); print(len(out), out.agrees.value_counts().to_dict())
