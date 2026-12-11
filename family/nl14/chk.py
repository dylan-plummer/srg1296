import numpy as np, igraph as ig
C=np.loadtxt("coords.txt",dtype=int); n=len(C)
assert len({tuple(r) for r in C})==n==1296
D=[int(x) for x in open("D.txt").read().split()]
key=lambda v: tuple(v)
idx={key(r):i for i,r in enumerate(C)}
Dset={key(C[d]) for d in D}
mod=np.array([2]*4+[3]*4)
A=np.zeros((n,n),dtype=np.int64)
for i in range(n):
    for d in Dset:
        A[i, idx[tuple((C[i]+np.array(d))%mod)]]=1
assert (A==A.T).all() and A.trace()==0 and (A.sum(1)==518).all()
A2=A@A; J=np.ones((n,n),dtype=np.int64); I=np.eye(n,dtype=np.int64)
k,l,m=518,202,210
print("srg identity:", (A2 == k*I + l*A + m*(J-I-A)).all())
ev=np.round(np.linalg.eigvalsh(A.astype(float))).astype(int); print("spectrum", dict(zip(*np.unique(ev,return_counts=True))))
g=ig.Graph.Adjacency(A.tolist(),mode="undirected")
print("|Aut| =", g.count_automorphisms(sh="fl"))
# clique bound: NL graphs have Delsarte bound 1 - k/s = 1+518/22; just record clique number upper via max clique? skip
