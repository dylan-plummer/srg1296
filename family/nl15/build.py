"""Reconstruct NL15(36) and its character dual. Python 3 standard library only."""
import hashlib
import itertools
import json
from collections import Counter
from pathlib import Path

HERE=Path(__file__).resolve().parent
B=list(itertools.product(range(2),repeat=4))
V=list(itertools.product(range(3),repeat=4))
W=[[(-1)**(sum(a*b for a,b in zip(s,t))%2) for t in B] for s in B]
diff=[[V.index(tuple((a-b)%3 for a,b in zip(s,t))) for t in V] for s in V]
real=[[2 if sum(a*b for a,b in zip(s,t))%3==0 else -1 for t in V] for s in V]


def fourier(D):
    rings=[[j for j in range(81) if 81*i+j in D] for i in range(16)]
    vals=[[sum(real[y][v] for v in ring) for y in range(81)] for ring in rings]
    F=[sum(w*vals[i][y] for i,w in enumerate(row)) for row in W for y in range(81)]
    assert all(x%2==0 for x in F)
    return [x//2 for x in F]


def powers(p,c):
    out={};v=(1,0,0,0)
    for i in range(p**4-1):
        assert v not in out
        out[v]=i
        a,b,e,d=v
        v=(-c*d%p,a,b,(e-d)%p)
    assert v==(1,0,0,0)
    out[(0,0,0,0)]=-1
    return out


def write_connset(D,name):
    idx=[powers(2,1),powers(3,2)]
    logs=sorted((idx[0][B[i//81]],idx[1][V[i%81]]) for i in D)
    line=lambda a:'-' if a==-1 else str(a)
    text='1296 555 234 240\n'+''.join(f'{line(a)} {line(b)}\n' for a,b in logs)
    (HERE/(name+'.txt')).write_text(text)


def verify_export(D,name):
    assert len(D)==555 and 0 not in D and all((i//81)*81+diff[0][i%81] in D for i in D)
    counts=[0]*1296
    for a in D:
        for b in D:counts[81*((a//81)^(b//81))+diff[a%81][b%81]]+=1
    assert counts==[555 if i==0 else 234 if i in D else 240 for i in range(1296)]
    nb=[sum(1<<(81*((a//81)^b)+diff[v][a%81]) for a in D) for b in range(16) for v in range(81)]
    assert all((r>>i)&1==0 and r.bit_count()==555 for i,r in enumerate(nb))
    for i,r in enumerate(nb):
        assert all((r&nb[j]).bit_count()==(234 if r>>j&1 else 240) for j in range(i))
    # Each triangle through vertex zero occurs once below.
    N=[v for v in range(1296) if nb[0]>>v&1]
    hist=Counter((nb[0]&nb[v]&nb[w]).bit_count() for i,v in enumerate(N) for w in N[:i] if nb[v]>>w&1)
    bits=[(nb[j]>>i)&1 for j in range(1296) for i in range(j)]
    assert len(bits)==839160 and len(bits)%6==0
    data=bytes([126,63,83,79])+bytes(63+sum(v<<(5-j) for j,v in enumerate(bits[i:i+6])) for i in range(0,len(bits),6))+b'\n'
    assert (data[1]-63)*4096+(data[2]-63)*64+data[3]-63==1296
    (HERE/(name+'.g6')).write_bytes(data)
    write_connset(D,name)
    return dict(spectrum=dict(sorted(Counter(fourier(D)).items())),difference_counts=dict(sorted(Counter(counts).items())),unordered_pairs=len(bits),triangle_max=max(hist),triangle_hist=dict(sorted(hist.items())),graph6_sha256=hashlib.sha256(data).hexdigest())


if __name__=='__main__':
    from seeds import connection_set
    D=connection_set()
    assert D==set(map(int,(HERE/'seed_indices.txt').read_text().split()))
    F=fourier(D); E={i for i,s in enumerate(F) if s==-21}
    assert Counter(F)=={555:1,15:740,-21:555}
    assert {i for i,s in enumerate(fourier(E)) if s==-21}==D
    (HERE/"dual_indices.txt").write_text("".join(f"{x}\n" for x in sorted(E)))
    ans={}
    for i,C in enumerate((D,E),1):
        stem=f'srg1296_555_234_240_class{i}'
        ans[i]=verify_export(C,stem)
        print(stem,'difference counts and 839160 unordered pairs verified, triangle maximum',ans[i]['triangle_max'],flush=True)
    (HERE/'verification.json').write_text(json.dumps(ans,indent=2)+'\n')
