"""Rebuild every graph from its connection set and verify the archived graph6 bytes."""
import hashlib
import itertools
import json
from pathlib import Path

HERE=Path(__file__).resolve().parent
DATA=HERE/'m15'
T=list(itertools.product(range(3),repeat=4))
index={p:i for i,p in enumerate(T)}
sub=[[index[tuple((x-y)%3 for x,y in zip(v,w))] for w in T] for v in T]
char=[[3*int(sum(x*y for x,y in zip(v,w))%3==0)-1 for w in T] for v in T]

def check(row):
    name=row['graph']
    D=set(map(int,(DATA/(name+'.txt')).read_text().split()))
    assert 0 not in D and len(D)==555
    assert {81*(x//81)+sub[0][x%81] for x in D}==D
    adj=[sum(1<<(81*(a^(x//81))+sub[t][x%81]) for x in D) for a in range(16) for t in range(81)]
    raw=(DATA/(name+'_555.g6')).read_bytes()
    assert hashlib.sha256(raw).hexdigest()==row['sha256']
    assert raw[:4]==bytes((126,63,83,79)) and raw[-1:]==b'\n'
    assert len(raw)==4+839160//6+1
    j=0
    for v,nbr in enumerate(adj):
        assert nbr.bit_count()==555 and nbr>>v&1==0
        for u in range(v):
            edge=nbr>>u&1
            assert edge==((raw[4+j//6]-63)>>(5-j%6)&1)
            assert (nbr&adj[u]).bit_count()==(234 if edge else 240)
            j+=1
    slices=[[x%81 for x in D if x//81==a] for a in range(16)]
    vals=[[sum(v[t] for t in sl) for v in char] for sl in slices]
    dual=set()
    for b in range(16):
        for y in range(81):
            F=sum((-1)**((a&b).bit_count()%2)*vals[a][y] for a in range(16))
            assert F in ((1110,) if b==y==0 else (-42,30))
            if F==-42:dual.add(81*b+y)
    assert dual==set(map(int,(DATA/(row['dual']+'.txt')).read_text().split()))
    N=sorted(D)
    maximum=max((adj[0]&adj[u]&adj[v]).bit_count() for i,u in enumerate(N) for v in N[:i] if adj[u]>>v&1)
    assert maximum==row['common_neighbor_maximum_on_triangle']
    return adj

if __name__=='__main__':
    rows=json.loads((DATA/'verified.json').read_text())
    assert len({r['certificate_sha256'] for r in rows})==len(rows)
    for row in rows:
        check(row)
        print(row['graph'],row['dual'],'verified',flush=True)
