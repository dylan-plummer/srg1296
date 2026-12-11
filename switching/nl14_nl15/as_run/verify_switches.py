"""Independent all-pairs check on the exported graph6 files, with an archive comparison."""
from pathlib import Path
from collections import Counter
from itertools import combinations
import hashlib,json
D=Path(__file__).resolve().parent
old=D.parent/'open_construction_20261211b'

def read_graph(path):
    blob=path.read_bytes()
    assert blob[:4]==bytes([126,63,83,79]) and blob[-1:]==b'\n' and len(blob)==139865
    payload=blob[4:-1]
    assert all(63<=b<=126 for b in payload)
    rows=[0]*1296;j=0
    for i in range(1296):
        for h in range(i):
            if (payload[j//6]-63)>>(5-j%6)&1:
                rows[i]|=1<<h;rows[h]|=1<<i
            j+=1
    assert j==839160
    return blob,rows

def check(rec):
    blob,G=read_graph(D/'switched'/(rec['graph']+'.g6'))
    assert hashlib.sha256(blob).hexdigest()==rec['sha256']
    k=rec['degree'];l,m={518:(202,210),555:(234,240)}[k]
    for i,nb in enumerate(G):
        assert nb.bit_count()==k
        for j in range(i):
            assert (nb&G[j]).bit_count()==(l if nb>>j&1 else m)
    # Translation by F2^4 x ker(p), followed by ternary inversion, gives the two cells.
    p=rec['normal'];u=next(i for i in range(4) if p[i]);b=3**(3-u)
    for i,expected in zip([0,b],rec['q4']):
        nb=[v for v in range(1296) if G[i]>>v&1]
        ct=sum((G[i]&G[x]&G[y]).bit_count() for x,y in combinations(nb,2) if G[x]>>y&1)
        assert ct==3*expected
    assert rec['q4'][0]!=rec['q4'][1]

def signature(H):
    return tuple(sorted(H.items()))
def main():
    seen=set()
    for dirname in ['minimal518','aligned_hybrids']:
        for r in json.loads((old/dirname/'manifest.json').read_text()):
            h=Counter()
            for z in r['triangle_histograms']:
                h[sum(int(t)*v for t,v in z.items())//3]+=1296//len(r['triangle_histograms'])
            seen.add((r['k'],signature(h)))
    rows=json.loads((D/'switched/manifest.json').read_text())
    for r in rows:
        check(r);a,b=r['q4'];s=(r['degree'],signature({a:432,b:864}));assert s not in seen;seen.add(s)
        print(r['graph'],'verified',flush=True)
    print('graphs',len(rows),'unordered pair checks',len(rows)*839160)
if __name__=='__main__':main()
