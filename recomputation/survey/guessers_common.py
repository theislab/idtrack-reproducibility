"""survey.guessers_held recomputed: genevintage's answer set (its tie) holds a stated release, on the common stated
lists (human and mouse; every route answered: genevintage, cbGenes on ids and on symbols, the overlap), both halves less
the seen series; one row per list (a list is held when any of its stated releases is in the set).

Usage: python guessers_common.py
Reads (data root): experiments/survey/records/census/{guessers,readings,guessers_compared,guessers_compared_sealed}.jsonl;
(repository) src/idtrack_reproducibility/experiments/seen.tsv.
Writes nothing; prints the lists, series and the counts held by each guesser.
"""
import json
from common import DATA, REPO
C=str(DATA)+"/experiments/survey/records/census"; R=str(REPO)
seen={l.split('\t')[1] for l in open(R+"/src/idtrack_reproducibility/experiments/seen.tsv") if l.startswith('survey\t')}
g={}
for l in open(C+"/guessers.jsonl"):
    try: r=json.loads(l)
    except Exception: continue
    g[(r['content'],r['organism'])]=r
read={}
for l in open(C+"/readings.jsonl"):
    try: r=json.loads(l)
    except Exception: continue
    read[r['list']]=r
rows={}
for p in (C+"/guessers_compared.jsonl",C+"/guessers_compared_sealed.jsonl"):
    for l in open(p):
        try: r=json.loads(l)
        except Exception: continue
        rows[r['list']]=r
n=k=kx=ko=ki=0; ser=set()
for lst,r in rows.items():
    if r['organism'] not in ('homo_sapiens','mus_musculus') or not r['stated']: continue
    if r['fold']!='open' and r['series'] in seen: continue
    a=r['answers']
    if not all(a.get(x) for x in ('genevintage','cbgenes_ids','cbgenes_symbols','overlap')): continue
    rd=read[lst]; gg=g[(rd['content_file'],rd['organism'])]['genevintage']
    ties=set(gg.get('tie_ensembl') or [])
    s=[int(x) for x in r['stated']]
    n+=1; ser.add(r['series'])
    k+=any(x in ties for x in s); kx+=any(a['genevintage']==x for x in s)
    o=a['overlap']; ko+=any(o[0]<=x<=o[1] for x in s)
    i=a.get('idtrack')
    if i: ki+=any(i[0]<=x<=i[1] for x in s)
print(dict(lists=n, series=len(ser), genevintage_in_set=k, genevintage_exact=kx, overlap=ko, idtrack=ki))
