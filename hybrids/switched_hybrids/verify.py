"""Read the export, verify all graph pairs and distinguish its members by four-clique counts."""
from pathlib import Path
from collections import Counter
from itertools import combinations
from hashlib import sha256
import json,sys
D=Path(__file__).resolve().parent
def read(p):
    b=p.read_bytes()
    assert b[:4]==b'~?SO' and b[-1:]==b'\n' and len(b)==139865
    rows=[0]*1296
    bit=0
    for j in range(1296):
        for i in range(j):
            v=b[4+bit//6]-63
            assert 0<=v<=63
            if v & (32>>(bit%6)): rows[i]|=1<<j;rows[j]|=1<<i
            bit+=1
    return rows,sha256(b).hexdigest()
def q4(rows,i):
    Ns=[j for j in range(len(rows)) if rows[i]>>j&1]
    total=sum((rows[i]&rows[j]&rows[k]).bit_count() for j,k in combinations(Ns,2) if rows[j]>>k&1)
    assert total%3==0
    return total//3
def test_permutation(pi,rows):
    # A small generating set suffices to extend the local invariant from representatives.
    image=[1<<j for j in pi]
    tabs=[]
    for j in range(0,len(pi),8):
        tb=[0]
        for b in image[j:j+8]:tb+=[a|b for a in tb]
        tabs.append(tb)
    assert sorted(pi)==list(range(len(rows)))
    for i,r in enumerate(rows):
        z=0
        for tbl,v in zip(tabs,r.to_bytes(162,'little')):z|=tbl[v]
        assert z==rows[pi[i]]
def orbits(gens):
    result=[];rest=set(range(1296))
    while rest:
        v=min(rest);seen={v};seq=[v]
        for k in seq:
            for g in gens:
                if g[k] not in seen:seen.add(g[k]);seq.append(g[k])
        result.append(seq);rest-=seen
    return result
def previous():
    base=D.parent/'open_construction_20261211b'
    result={}
    def register(k,h):result[k,tuple(sorted(h.items()))]=True
    for p in ('minimal518','aligned_hybrids'):
        for r in json.loads((base/p/'manifest.json').read_text()):
            hist=Counter()
            for hh in r['triangle_histograms']:
                hist[sum(int(k)*v for k,v in hh.items())//3]+=1296//len(r['triangle_histograms'])
            register(r['k'],hist)
    for r in json.loads((D.parent/'mathieu_matching_20261211/manifest.json').read_text()):
        register(r['degree'],{int(k):v for k,v in r['histogram'].items()})
    return result
def main(build):
    rows=json.loads((D/'manifest.json').read_text());seen=previous() if build else {}
    evidence={} if build else json.loads((D/'four_cliques.json').read_text())
    for r in rows:
        k=r['degree'];g,h=read(D/(r['name']+'.g6'));assert h==r['sha256']
        lam,mu={518:(202,210),555:(234,240)}[k]
        for i,row in enumerate(g):
            assert row.bit_count()==k and not row>>i&1
            for j in range(i):
                assert (row&g[j]).bit_count()==(lam if row>>j&1 else mu)
        if build:
            import igraph
            edges=[(i,j) for i,row in enumerate(g) for j in range(i) if row>>j&1]
            G=igraph.Graph(n=len(g),edges=edges)
            assert G.count_automorphisms()==r['automorphisms']
            gens=G.automorphism_group()
        else:gens=evidence[r['name']]['generators']
        for p in gens:test_permutation(p,g)
        parts=orbits(gens)
        assert sorted(map(len,parts))==r['orbit_sizes']
        hist=Counter()
        for orb in parts:hist[q4(g,orb[0])]+=len(orb)
        key=k,tuple(sorted(hist.items()));assert len(hist)>1 and key not in seen;seen[key]=True
        if build:evidence[r['name']]=dict(histogram=dict(hist),generators=gens)
        else:assert hist=={int(a):b for a,b in evidence[r['name']]['histogram'].items()}
        print(r['name'],'all 839160 pairs checked','|Aut|',r['automorphisms'],'clique counts',sorted(hist.items()),flush=True)
    if build:(D/'four_cliques.json').write_text(json.dumps(evidence)+'\n')
    print('total',len(rows)*839160,'pairs',flush=True)
if __name__=='__main__':main('--build' in sys.argv)
