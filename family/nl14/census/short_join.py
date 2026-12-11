"""Complete the three order-three binary orbits with the six 27-slices held fixed."""
from itertools import combinations
from collections import Counter
import numpy as np
from fourier import C,OUT,IDX,NEG,ft,load,verify,save,orbits


def cat(O,a):
    parts=[o for o in O if o[0]//81==a and o[0]%81]
    assert len(parts)==20
    vectors=np.zeros((20,81),dtype=np.int16)
    for i,o in enumerate(parts):
        v=[n%81 for n in o if n//81==a]
        assert len(v)==4
        vectors[i,v]=1
    F=vectors@C//2
    choices=np.array(list(combinations(range(20),9)),dtype=np.uint8)
    passed=[]
    for ch in np.array_split(choices,48):
        vals=F[ch].sum(1)
        passed.extend(ch[np.all(vals[:,1:]%9==0,axis=1)])
    P=np.zeros((len(passed),20),dtype=np.int16)
    for i,inds in enumerate(passed):P[i,inds]=1
    return parts,P


def run(D,name):
    O=orbits()
    # The arms of each triple are developed by the supplied order-twelve stabilizer.
    # Restrict to one character for each distinct linear equation.
    basis=np.zeros((len(O),1296),dtype=np.int16)
    for i,o in enumerate(O):basis[i,o]=1
    F=np.array([ft(b.reshape(16,81)) for b in basis]).reshape(len(O),1296)
    _,chosen=np.unique(F[:,1:].T,axis=0,return_index=True)
    chosen+=1
    A=D.copy()
    cats=[]; spectra=[]; locs=[]
    for a in (1,3,5):
        parts,P=cat(O,a);locs.append(parts);cats.append(P)
        spectra.append(P@F[[O.index(o) for o in parts]][:,chosen])
        for o in parts:A.ravel()[o]=0
    base=ft(A).ravel()[chosen]
    print(name,"local catalogues",list(map(len,cats)),flush=True)
    # For each equation and each possible partial value, index the allowed third arms by bit set.
    def bitmap(m):
        return int.from_bytes(np.packbits(m,bitorder="little").tobytes(),"little")
    sx,sy,sz=spectra
    masks=[]; good=[]
    for col,s in enumerate(sz.T):
        ms={}
        for v in np.unique(s):
            valid=bitmap(s==v)
            for target in (-22,14):
                delta=int(target-v-base[col]);ms[delta]=ms.get(delta,0)|valid
        masks.append(ms)
    # Filter whole candidates even before pairing them.
    keep=np.ones(len(sx),dtype=bool)
    for i,m in enumerate(masks):
        allowed=set(d-y for d in m for y in np.unique(sy[:,i]))
        keep &= np.isin(sx[:,i],list(allowed))
    print(name,"first arms after scalar pruning",int(keep.sum()),flush=True)
    order=np.argsort([len(m)*len(set(sy[:,i])) for i,m in enumerate(masks)])
    n=0
    for x in np.flatnonzero(keep):
        ys=np.arange(len(sy))
        for i in order:
            ys=ys[np.isin(sy[ys,i],np.array(list(masks[i]))-sx[x,i])]
            if not len(ys):break
        for y in ys:
            bits=(1<<len(sz))-1
            for i in order:
                bits &= masks[i][int(sx[x,i]+sy[y,i])]
                if not bits:break
            while bits:
                z=(bits&-bits).bit_length()-1;bits&=bits-1
                V=A.copy()
                for p,c,j in zip(locs,cats,(x,y,z)):
                    for o,val in zip(p,c[j]):V.ravel()[o]=val
                assert verify(V)[:3]==(518,202,210)
                save(V,f"join_{name}_{n}.txt")
                n+=1
    print(name,"complete labelled solutions",n,flush=True)


if __name__=="__main__":
    run(load(),"source")
