"""All possible 27-slices, via the ten ternary quadratic moment equations."""
import numpy as np
from fourier import C, NEG, OUT, THREE

P=np.array([i for i in range(1,81) if i<NEG[i]])


def half(points, sign):
    i,j=np.triu_indices(4)
    vec=THREE[points][:,i]*THREE[points][:,j]%3
    sums=np.zeros((1<<20,10),dtype=np.int8)
    sizes=np.zeros(1<<20,dtype=np.int8)
    for k,v in enumerate(vec):
        t=1<<k
        sums[t:2*t]=(sums[:t]+v)%3
        sizes[t:2*t]=sizes[:t]+1
    return ((sign*sums)%3)@(3**np.arange(10))+59049*(sizes.astype(int) if sign==1 else 13-sizes.astype(int))


def catalogue():
    u=half(P[:20],1)
    v=half(P[20:],-1)
    ix=np.argsort(v)
    vs=v[ix]
    left=np.searchsorted(vs,u)
    n=np.searchsorted(vs,u,side="right")-left
    ids=np.repeat(np.arange(len(u)),n)
    pos=np.repeat(left,n)+np.arange(len(ids))-np.repeat(np.cumsum(n)-n,n)
    pairs=(ids.astype(np.uint64)+(ix[pos].astype(np.uint64)<<np.uint64(20)))
    spectra=np.empty((len(pairs),81),dtype=np.int8)
    for x in np.array_split(np.arange(len(pairs)),64):
        bits=((pairs[x,None]>>np.arange(40,dtype=np.uint64))&1).astype(np.int16)
        F=1+bits@C[P].astype(np.int16)
        assert np.all(F%9==0) and np.all(F[:,0]==27)
        spectra[x]=F
    return spectra,pairs


if __name__=="__main__":
    S,p=catalogue()
    print("all 27-slices",len(S),flush=True)
