"""Complete NL14 with two order-three orbits of 36-slices prescribed.

Each nontrivial ternary frequency admits only 1,010 integral binary
columns with zero-slice coefficient -4 or 5. Transport a column over
its stabilizer orbit and invert all eight orbit choices exactly.
"""
import itertools
from collections import Counter, defaultdict
import numpy as np
from fourier import C, DATA, IDX, NEG, OUT, W, action, ft, load, orbits, save, verify
from short_join import cat


def frequency_orbits():
    mats = np.loadtxt(DATA/"stab_mats.txt", dtype=int).reshape(4,4,4)
    gens = []
    for a,b in zip(mats[::2],mats[1::2]):
        binary = action(a,b)[:,0]//81
        ternary = np.argsort(action(a.T,b.T)[0])
        gens.append((binary,ternary))
    group = [(np.arange(16),np.arange(81))]
    keys = {tuple(group[0][0])+tuple(group[0][1])}
    for a,b in group:
        for c,d in gens:
            p,q = a[c], b[d]
            key = tuple(p)+tuple(q)
            if key not in keys:
                keys.add(key)
                group.append((p,q))
    assert len(group)==12
    orbits_y = []
    used = {0}
    for y in range(1,81):
        if y in used:
            continue
        moved = [(int(b[y]),a) for a,b in group]
        used.update(j for j,_ in moved)
        orbits_y.append((y,moved))
    return orbits_y


def complete():
    D = load()
    O = orbits()
    FY = frequency_orbits()
    bits = (np.arange(65536)[:,None] >> np.arange(16)) & 1
    all_cols = (14-36*bits)@W
    cols = all_cols[np.all(all_cols%16==0,axis=1)]//16
    cols = cols[np.isin(cols[:,0],[-4,5])]
    assert len(cols)==1010
    fixed = np.flatnonzero(D.sum(1)==36)
    binary_spectrum = D@C//2
    known = set()
    for rep in (1,3,5):
        parts, choose = cat(O,rep)
        basis = np.zeros((20,16,81),dtype=np.int16)
        for i,o in enumerate(parts):
            basis[i].ravel()[o]=1
        varying = np.flatnonzero(basis.sum(axis=(0,2)))
        assert len(varying)==3
        tables = []
        keys = []
        for y,moved in FY:
            # For each admissible column, verify the stabilizer and develop
            # the unknown entries over its complete ternary frequency orbit.
            stable = cols
            for j,a in moved:
                if j==y:
                    stable = stable[np.all(stable[:,a]==stable,axis=1)]
            bykey = defaultdict(list)
            for col in stable:
                key = tuple(col[fixed])
                image = np.zeros((16,81),dtype=np.int16)
                for j,a in moved:
                    image[a,j]=col
                assert np.array_equal(image,image[:,NEG])
                bykey[key].append(image)
            tables.append(bykey)
            arr = np.tile(binary_spectrum[fixed,y],(len(choose),1))
            var_mask = np.isin(fixed,varying)
            arr[:,var_mask]=choose @ (basis[:,varying]@C[:,y]//2)
            keys.append(arr)
        alive = 0
        tested = 0
        distinct = set()
        for idx in range(len(choose)):
            domains = [t.get(tuple(k[idx])) for t,k in zip(tables,keys)]
            if not all(domains):
                continue
            alive+=1
            sizes = D.sum(axis=1)
            # Feasibility for the zero slice and one representative of the
            # six 27-slices suffices once all nine 36-slices are fixed.
            partial = [np.stack([im[[0,2]]@C//2 for im in dm])
                       for dm in domains]
            order = sorted(range(len(domains)),key=lambda j:len(domains[j]),reverse=True)
            bounds_lo = np.zeros((len(order)+1,2,81),dtype=int)
            bounds_hi = bounds_lo.copy()
            for h in range(len(order)-1,-1,-1):
                p = partial[order[h]]
                bounds_lo[h]=bounds_lo[h+1]+p.min(axis=0)
                bounds_hi[h]=bounds_hi[h+1]+p.max(axis=0)
            def join(h,total,path):
                nonlocal tested
                lo = total+bounds_lo[h]
                hi = total+bounds_hi[h]
                if np.any(((lo>0)|(hi<0)) & ((lo>81)|(hi<81))):
                    return
                if h==len(order):
                    tested+=1
                    inverse = np.tile(sizes[:,None],(1,81))
                    for j,i in path:
                        inverse += domains[j][i]@C//2
                    assert np.all((inverse==0)|(inverse==81))
                    V=inverse//81
                    assert verify(V)[:3]==(518,202,210)
                    key=V.astype('uint8').tobytes()
                    distinct.add(key)
                    if key not in known:
                        save(V,f"mixed_{len(known)}.txt")
                        known.add(key)
                    return
                j=order[h]
                for i,p in enumerate(partial[j]):
                    join(h+1,total+p,path+[(j,i)])
            join(0,sizes[[0,2],None],[])
        assert D.astype('uint8').tobytes() in distinct
        print("varying 36-slice",rep,"catalogue",len(choose),"surviving column filters",alive,
              "verified",tested,"distinct",len(distinct),"total unique",len(known),flush=True)


if __name__=="__main__":
    complete()
