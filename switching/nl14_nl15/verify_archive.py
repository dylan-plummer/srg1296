"""Run in the extracted graph archive with Python 3.10+."""
import json, hashlib, sys
from pathlib import Path
from collections import Counter
from itertools import combinations,product
def run():
    D=Path(__file__).resolve().parent;roots=list(product(range(3),repeat=4));idx={v:i for i,v in enumerate(roots)}
    rows=json.loads((D/'manifest.json').read_text());seen=set()
    for row in rows:
        n,k,l,m=row['parameters'];f=D/(row['graph']+'.g6');blob=f.read_bytes()
        assert blob[:4]==bytes((126,63,83,79)) and blob[-1:]==b'\n' and len(blob)==139865
        assert hashlib.sha256(blob).hexdigest()==row['sha256'] and all(63<=b<=126 for b in blob[4:-1])
        G=[0]*n;p=0
        for i in range(n):
            for j in range(i):
                if (blob[4+p//6]-63)>>(5-p%6)&1:G[i]|=1<<j;G[j]|=1<<i
                p+=1
        for i,R in enumerate(G):
            assert R.bit_count()==k
            for j in range(i):assert (G[j]&R).bit_count()==(l if R>>j&1 else m)
        if 'normal' in row:
            blocks=[[j for j,t in enumerate(roots) if sum(a*b for a,b in zip(row['normal'],t))%3==s] for s in range(3)]
        else:
            blocks=[];seen_points=set()
            for i,t in enumerate(roots):
                if i in seen_points:continue
                c=[idx[tuple((a+b)%3 for a,b in zip(t,roots[v]))] for v in row['subgroup']]
                blocks.append(c);seen_points.update(c)
        # Verify all the translations used to deduce the multiplicities.
        subgroup=set(blocks[0]);assert 0 in subgroup
        add=lambda u,v:idx[tuple((a+b)%3 for a,b in zip(roots[u],roots[v]))]
        gens=[];s={0}
        for t in sorted(subgroup):
            if t not in s:
                gens.append(t);s.update(add(i,v) for i in tuple(s) for v in (t,add(t,t)))
        assert s==subgroup
        perm=[[81*((i//81)^b)+i%81 for i in range(n)] for b in (1,2,4,8)]
        perm.extend([[81*(i//81)+add(i%81,t) for i in range(n)] for t in gens])
        for g in perm:
            for i,R in enumerate(G):
                assert all((R>>j&1)==(G[g[i]]>>g[j]&1) for j in range(i))
        h=Counter()
        for c in blocks:
            i=c[0];N=[x for x in range(n) if G[i]>>x&1]
            ct=sum((G[i]&G[x]&G[y]).bit_count() for x,y in combinations(N,2) if G[x]>>y&1)
            assert ct%3==0;h[ct//3]+=16*len(c)
        key=k,tuple(sorted(h.items()));assert key not in seen and len(h)>1;seen.add(key)
        assert {str(a):b for a,b in h.items()}==row['histogram']
        print(row['graph'],'OK',flush=True)
    print(len(rows),'distinct graphs;',len(rows)*839160,'unordered vertex pairs checked')
if __name__=='__main__':run()
