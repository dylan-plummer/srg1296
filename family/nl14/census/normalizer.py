"""Linear relabellings that preserve the witnessed order-twelve group."""
import itertools
import numpy as np
from fourier import DATA, action, orbits
from phase_lifts import kernel


def intertwiners(s,t,ss,tt,p):
    E=np.eye(16,dtype=int).reshape(16,4,4)
    rel=np.concatenate([(s@E-E@ss).reshape(16,16),(t@E-E@tt).reshape(16,16)],axis=1)
    ker=kernel(rel.T,p)
    coeff=np.array(list(itertools.product(range(p),repeat=len(ker))),dtype=np.int16)
    space=((coeff@ker)%p).reshape(-1,4,4)
    return space[np.rint(np.linalg.det(space)).astype(int)%p!=0]


def normalizer():
    s2,s3,t2,t3=np.loadtxt(DATA/"stab_mats.txt",dtype=int).reshape(4,4,4)
    pools=[]
    for i,j,k in itertools.product((1,2),range(3),(1,3)):
        factors=[]
        for p,s,t in ((2,s2,t2),(3,s3,t3)):
            ss=np.linalg.matrix_power(s,i)%p
            tt=np.linalg.matrix_power(s,j)@np.linalg.matrix_power(t,k)%p
            factors.append(intertwiners(s,t,ss,tt,p))
        pools.append(factors)
    O=orbits()
    reps=np.array([o[0] for o in O])
    orb=np.empty(1296,dtype=np.int16)
    for i,o in enumerate(O):orb[o]=i
    perms=set()
    for left,right in pools:
        for a,b in itertools.product(left,right):
            f=action(a,b).ravel()
            perms.add(tuple(orb[f[reps]]))
    size=sum(len(l)*len(r) for l,r in pools)
    perms=np.array(sorted(perms),dtype=np.int16)
    assert np.all(np.sort(perms,axis=1)==np.arange(len(O)))
    print("linear normalizer",size,"distinct permutations on its orbit variables",len(perms),flush=True)
    return reps,perms


if __name__=="__main__":
    normalizer()
