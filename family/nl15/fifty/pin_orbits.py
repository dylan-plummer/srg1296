"""Orbits of complete pinned slice assignments under simultaneous axis stabilizers."""
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path
from enumerate_pins import OUT, models, cases_cached, elements, binary_cached, np, TWO, P, INC, bits, W, contragredient, orbits
from actions import stab
from line import joins,trans

def normalizer(V,p,f,g,S):
    gens=np.asarray(stab(V,p,f,g),np.int16)
    identity=np.arange(len(V),dtype=np.int16)
    H=[identity];seen={identity.tobytes()}
    for x in H:
        for h in gens:
            y=h[x]
            if y.tobytes() not in seen:H.append(y);seen.add(y.tobytes())
    N=[]
    for x in H:
        z=x[S[1][np.argsort(x)]]
        for t,y in enumerate(S):
            if np.array_equal(y,z):
                N.append((t,x));break
    return N

def generate(only_generators=False):
    m=15;n=0x9e53b1d6a4;r=models(15)[19]
    hits=joins(m,r,n);keys=sorted(hits[0]);lookup={tuple(v[k] for k in keys):i for i,v in enumerate(hits)}
    assert len(lookup)==len(hits)
    q,ax=binary_cached(m);z,_=cases_cached(m)[r[1]]
    B,T=elements(*r[3:]);I=(TWO[1:]@TWO[1:].T)%2==0
    E=np.array([np.r_[0,1+contragredient(h[1:]-1,I)] for h in B])
    U=np.array([contragredient(h,INC) for h in T])
    binN=normalizer(TWO[1:],2,q[1:]%2,ax,B[:,1:]-1)
    terN=normalizer(P,3,bits(z),bits(n),T)
    print('normalizers',len(binN),len(terN),'keys',keys,flush=True)
    S=[]
    for exp,x in binN:
        for exp1,y in terN:
            if exp!=exp1:continue
            actions=[]
            for b,t,grp,F in [(np.r_[0,1+x],y,B,T),(np.r_[0,1+contragredient(x,I)],contragredient(y,INC),E,U)]:
                actions.append((b,t,grp,F))
            S.append(actions)
    # Only a generating set is needed for orbit traversal.
    from sympy.combinatorics import Permutation,PermutationGroup
    small=[];pg=PermutationGroup(Permutation(list(range(56))))
    for action in S:
        b,y,_,_=action[0];g=Permutation(b.tolist()+list(map(int,16+y)))
        if not pg.contains(g):
            small.append(action);pg=PermutationGroup(pg.generators+[g])
    assert pg.order()==len(S)
    print('paired group',len(S),'generators',len(small),flush=True)
    if only_generators:return small
    perm=[]
    for action in small:
        converts=[]
        for side,a in keys:
            b,y,bg,tg=action[side]
            u=next((key,t) for key in keys if key[0]==side for t,h in enumerate(bg) if h[b[a]]==key[1])
            dst,t=u;g=tg[t][y]
            converts.append((keys.index(dst),{v:trans(v,g) for v in {hit[side,a] for hit in hits}}))
        idx=[]
        for hit in hits:
            new=[0]*len(keys)
            for key,(j,d) in zip(keys,converts):new[j]=d[hit[key]]
            idx.append(lookup[tuple(new)])
        perm.append(np.array(idx))
    ix,parts=orbits(perm,len(hits))
    print('orbits',len(parts),'sizes',Counter(map(len,parts)),flush=True)
    (OUT/'pins_orbits.json').write_text(json.dumps([{'rep':o[0],'size':len(o)} for o in parts])+'\n')
if __name__=='__main__':generate()
