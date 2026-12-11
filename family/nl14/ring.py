import numpy as np, itertools, collections
C=np.loadtxt("coords.txt",dtype=int); D=[int(x) for x in open("D.txt").read().split()]
S={tuple(C[d]) for d in D}
F3=list(itertools.product(range(3),repeat=4)); F2=list(itertools.product(range(2),repeat=4))
ring={a:{b for b in F3 if a+b in S} for a in F2}
add3=lambda x,y: tuple((i+j)%3 for i,j in zip(x,y))
def period_subgroup(X):  # largest H with X+H=X
    return [h for h in F3 if {add3(x,h) for x in X}==X]
big=[a for a in F2 if any(a) and len(ring[a])==27]; small=[a for a in F2 if any(a) and len(ring[a])==36]
# is set of 'big' a's plus 0 a union of 2-dim subspaces?
add2=lambda x,y: tuple((i+j)%2 for i,j in zip(x,y))
B=set(big); print("27-rings:",len(big),"36-rings:",len(small))
print("27-set closed pattern: sums of pairs in set:", collections.Counter(add2(x,y) in B for x,y in itertools.combinations(big,2)))
for a in F2:
    if not any(a): continue
    H=period_subgroup(ring[a]); print(a,len(ring[a]),"period |H|=",len(H))
# zero ring
H0=period_subgroup(ring[(0,0,0,0)]); print("zero ring size",len(ring[(0,0,0,0)]),"period",len(H0))
# does zero ring = union of 4 lines (1-dim subspaces? sizes) : LS4(9) from 4 subgroups of order 9 meeting trivially?
Z=ring[(0,0,0,0)]
subs=set()
for x in Z:
    for y in Z:
        Hs={add3(add3(tuple(i*a%3 for a in x), tuple(j*b%3 for b in y)),(0,0,0,0)) for i in range(3) for j in range(3)}
        if len(Hs)==9 and all(h in Z or not any(h) for h in Hs): subs.add(frozenset(Hs))
print("order-9 subgroups inside zero ring:",len(subs))
