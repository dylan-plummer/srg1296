"""Reconstruct fourteen SRG connection sets from fifty projective masks, using only Python."""
from itertools import product
from pathlib import Path
import json

HERE=Path(__file__).resolve().parent
B=list(product(range(2),repeat=4))
T=list(product(range(3),repeat=4))
P=[t for t in T if any(t) and next(x for x in t if x)==1]
zero=(0,)*4
A=((0,1,0,0),(1,1,0,0),(0,0,1,0),(0,0,0,1))
M=((2,2,2,0),(1,0,1,2),(0,0,1,0),(0,0,0,1))

def act(v,m,p):
    return tuple(sum(a*row[i] for a,row in zip(v,m))%p for i in range(4))

def original(masks):
    D=set()
    for a,h in enumerate(masks):
        b=B[a];points=[v for j,v in enumerate(P) if (h>>j)&1]
        points+=[tuple(-x%3 for x in v) for v in points]
        if a in (1,2,3):points.append(zero)
        for _ in range(3):
            D.update(81*B.index(b)+T.index(v) for v in points)
            b=act(b,A,2);points=[act(v,M,3) for v in points]
    return D

def dual(D):
    slices=[[T[g%81] for g in D if g//81==a] for a in range(16)]
    spectra=[[sum(3*int(sum(t*y for t,y in zip(v,w))%3==0)-1 for v in S) for w in T] for S in slices]
    E=set()
    for b in range(16):
        for j in range(81):
            s=sum((-1)**((a&b).bit_count()%2)*row[j] for a,row in enumerate(spectra))
            assert s in ((1110,) if b==j==0 else (30,-42))
            if s==-42:E.add(81*b+j)
    return E

def pairs():
    seeds=json.loads((HERE/'m15'/'short_seeds.json').read_text())
    for row in seeds['nonzero_labels_1_to_7']:
        D=original([int(h,16) for h in [seeds['zero_label'],*row]])
        yield D,dual(D)

if __name__=='__main__':
    for j,pair in enumerate(pairs()):
        for s,S in enumerate(pair):
            i=2*j+s+1
            saved=(HERE/'m15'/f'class_{i:03d}.txt').read_text().split()
            assert S==set(map(int,saved))
            print(i,len(S),'reconstructed')
