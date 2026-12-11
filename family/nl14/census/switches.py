"""Find exact subgroup Fourier trades and coset Godsil--McKay switches."""
from itertools import combinations
from collections import Counter
import numpy as np
from fourier import TWO,THREE,IDX,OUT,load,dual,verify,save,ft


def subspaces(V,p):
    radix=p**np.arange(3,-1,-1)
    shifts=((V[:,None,:]+V)%p)@radix
    spaces={frozenset([0])}
    todo=list(spaces)
    for S in todo:
        for j in range(1,len(V)):
            if j in S:continue
            span=frozenset(shifts[x,y] for x in S for y in ((k*V[j]%p)@radix for k in range(p)))
            if span not in spaces:
                spaces.add(span);todo.append(span)
    for S in sorted(spaces,key=lambda h:(len(h),sorted(h))):
        H=np.array(sorted(S))
        classes=np.array(sorted({tuple(sorted(shifts[j,H])) for j in range(len(V))}))
        quotient=np.empty(len(V),dtype=int)
        for j,cl in enumerate(classes): quotient[cl]=j
        reps=classes[:,0]
        yield H,classes,quotient[shifts[np.ix_(reps,reps)]]


def run(D,tag):
    sub2=list(subspaces(TWO,2));sub3=list(subspaces(THREE,3))
    assert len(sub2)==67 and len(sub3)==212
    counts=Counter()
    for H,X,P in sub2:
        for L,Y,Q in sub3:
            h=len(H)*len(L)
            G=IDX[X[:,None,:,None],Y[None,:,None,:]].reshape(len(X)*len(Y),h)
            weights=D.ravel()[G].sum(axis=1)
            if h==36:
                for ib,U in enumerate(X):
                    A=D[np.ix_(U,L)]
                    if not np.all(A==A[:,:1]) or A.sum()!=18: continue
                    # A balanced binary function on the four points of U is affine-linear.
                    V=D.copy()
                    V[np.ix_(U,L)]=1-A
                    if V[0,0] or set(ft(V).ravel()[1:])!={14,-22}:continue
                    assert verify(V)[:3]==(518,202,210)
                    save(V,f"trade_{tag}_{counts['trade']}.txt")
                    counts["trade"]+=1
            if h<=2 or h%2 or len(G)==1:continue
            bad=np.flatnonzero((weights!=0)&(weights!=h)&(2*weights!=h))
            if len(bad)>len(G)//2:continue
            gens=[divmod(int(z),len(Y)) for z in bad]
            component={(0,0)}
            for i,j in gens:
                if (i,j) in component:continue
                old=list(component)
                a,b=i,j
                while (a,b) not in component:
                    component.update((P[a,c],Q[b,d]) for c,d in old)
                    a,b=P[a,i],Q[b,j]
            if len(component)<len(G) and any(weights[z]==h//2 and divmod(z,len(Y)) not in component
                                             for z in range(len(G))):
                print(tag,"GM",list(H),list(L),len(G)//len(component), flush=True)
                counts["GM"]+=1
    print(tag,counts,flush=True)


if __name__=="__main__":
    D=load()
    run(D,"source")
    run(dual(D),"dual")
