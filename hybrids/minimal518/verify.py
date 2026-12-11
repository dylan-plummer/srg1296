"""Rebuild each graph from its two connection sets, verify graph6 and all vertex pairs."""
import hashlib,json
from collections import Counter
from itertools import product
from pathlib import Path
here=Path(__file__).resolve().parent
ternary=list(product(range(3),repeat=4));lookup={v:i for i,v in enumerate(ternary)}
sub=[[lookup[tuple((x-y)%3 for x,y in zip(a,b))] for b in ternary] for a in ternary]
def check(r):
    k,l,m=r['k'],r['lam'],r['mu'];I=set(r['base_indices']);J=set(r['replacement_indices'])
    assert all(len(s)==k and 0 not in s for s in (I,J))
    for s in (I,J):
        assert all(81*(x//81)+sub[0][x%81] in s for x in s)
    q=r['normal_vector'];h=r['normal']
    sites=[((i//81)&h).bit_count()%2 if q is None else sum(x*y for x,y in zip(q,ternary[i%81]))%3 for i in range(1296)]
    if 'normal_masks' in r:
        sites=[sum((((i//81)&b).bit_count()%2)<<d for d,b in enumerate(r['normal_masks'])) for i in range(1296)]
    selected=set(r.get('replace_cosets',range(r['cosets_taken'])))
    assert all(sites[i]==0 for i in I^J)
    G=[0]*1296;blob=(here/(r['graph']+'.g6')).read_bytes()
    assert hashlib.sha256(blob).hexdigest()==r['sha256'] and len(blob)==4+839160//6+1 and blob[:4]==bytes((126,63,83,79))
    p=0
    for i in range(1296):
        for j in range(i):
            S=J if sites[i]==sites[j] and sites[i] in selected else I
            d=81*((i//81)^(j//81))+sub[i%81][j%81];b=int(d in S)
            assert b==(blob[4+p//6]-63)>>(5-p%6)&1
            if b:G[i]|=1<<j;G[j]|=1<<i
            p+=1
    for i,adj in enumerate(G):
        assert adj.bit_count()==k
        for j in range(i):assert (adj&G[j]).bit_count()==(l if adj>>j&1 else m)
    H=[]
    for t,z in enumerate(r['triangle_histograms']):
        i=sites.index(t);N=[u for u in range(1296) if G[i]>>u&1]
        hist=Counter((G[i]&G[u]&G[v]).bit_count() for j,u in enumerate(N) for v in N[:j] if G[u]>>v&1)
        assert dict(hist)=={int(k):v for k,v in z.items()} and sum(hist.values())==k*l//2
        H.append(tuple(sorted(hist.items())))
    counts=Counter(H);assert len(counts)>1
    return tuple(sorted((h,c*1296//len(H)) for h,c in counts.items()))
if __name__=='__main__':
    rows=json.loads((here/'manifest.json').read_text());classes=Counter()
    for row in rows:
        h=check(row);classes[row['k'],h]+=1;print(row['graph'],839160,flush=True)
    assert len({r['certificate'] for r in rows})==len(rows)
    print('graphs',len(rows),'distinct vertex histogram multisets',len(classes),'pair counts',len(rows)*839160)
