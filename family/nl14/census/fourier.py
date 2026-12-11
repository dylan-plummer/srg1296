"""Exact analysis in lexicographic F2^4 x F3^4 coordinates. No GAP arithmetic."""
import csv
import itertools
from collections import Counter
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent
SOURCE = OUT.parents[1] / "pds_hybrid_1296"
DATA = SOURCE / "verify_518"
TWO = np.array(list(itertools.product(range(2), repeat=4)))
THREE = np.array(list(itertools.product(range(3), repeat=4)))
W = 1-2*((TWO@TWO.T)%2)
# Doubled real part of the ternary character table. Exact on inverse-closed sets.
C = 3*((THREE@THREE.T)%3 == 0).astype(int)-1
NEG = (-THREE%3)@np.array([27,9,3,1])
IDX = np.arange(1296).reshape(16,81)


def load():
    row, = (r for r in csv.DictReader((SOURCE/"hybrid_discoveries.csv").open())
            if (r["n"],r["gid"],r["k"],r["lam"],r["mu"]) == ("1296","3609","518","202","210"))
    hit = list(map(int,row["pds_set"].split()))
    assert sorted(hit) == sorted(map(int,(DATA/"D.txt").read_text().split()))
    coord = np.loadtxt(DATA/"coords.txt", dtype=int)
    assert set(map(tuple,coord)) == {tuple(a)+tuple(b) for a in TWO for b in THREE}
    flat = 81*(coord[:,:4]@[8,4,2,1]) + coord[:,4:]@[27,9,3,1]
    D = np.zeros(1296,dtype=int)
    D[flat[hit]] = 1
    return D.reshape(16,81)


def ft(D):
    assert np.array_equal(D,D[:,NEG])
    doubled = W@D@C
    assert not (doubled%2).any()
    return doubled//2


def verify(D):
    D=np.asarray(D,dtype=np.int64)
    assert D[0,0]==0 and np.all((D==0)|(D==1))
    F=ft(D)
    (s,ns),(r,nr)=sorted(Counter(F.ravel()[1:]).items())
    k=int(D.sum())
    mu=k+int(r*s)
    lam=mu+int(r+s)
    assert np.array_equal(ft(F**2),1296*((k-mu)*(IDX==0)+(lam-mu)*D+mu))
    return k,lam,mu,int(r),int(s)


def dual(D):
    return (ft(D)==verify(D)[-1]).astype(int)


def action(a,b):
    return 81*(((TWO@a)%2)@[8,4,2,1])[:,None]+(((THREE@b)%3)@[27,9,3,1])[None,:]


def orbits():
    s2,s3,t2,t3=np.loadtxt(DATA/"stab_mats.txt",dtype=int).reshape(4,4,4)
    permutations = [action(s2,s3).ravel(),action(t2,t3).ravel(),IDX[:,NEG].ravel()]
    out=[]
    seen=set()
    for p in range(1296):
        if p in seen: continue
        o=[p]; seen.add(p)
        for i in o:
            for g in permutations:
                j=int(g[i])
                if j not in seen:
                    seen.add(j)
                    o.append(j)
        out.append(o)
    return out


def graph(D):
    import igraph as ig
    return ig.Graph.Adjacency(adj(D).tolist(), mode="undirected")


def adj(D):
    x=np.arange(16)
    diff=((THREE[:,None,:]-THREE)%3)@[27,9,3,1]
    return D[(x[:,None]^x)[...,None,None],diff].transpose(0,2,1,3).reshape(1296,1296)


def save(D,name):
    (OUT/name).write_text("\n".join(map(str,np.flatnonzero(D)))+"\n")


if __name__=="__main__":
    D=load()
    E=dual(D)
    for name,V in (("source",D),("dual",E)):
        print(name,verify(V),"binary slices",V.sum(1),flush=True)
    assert np.array_equal(dual(E),D)
    save(E,"dual.txt")
    print("orbit sizes",Counter(map(len,orbits())),flush=True)
    A=graph(D); B=graph(E)
    print("dual isomorphic",A.isomorphic_bliss(B,sh1="fl",sh2="fl"),flush=True)
