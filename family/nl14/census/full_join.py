"""Exact five-slice join for the witnessed C3 semidirect C4 subgroup."""
import argparse
from collections import defaultdict
import itertools
import numpy as np
from fourier import C, NEG, OUT, W, adj, dual, graph, load, orbits, save, verify
from long_catalogue import catalogue
from mixed_join import frequency_orbits
from short_join import cat


def bitmap(v):
    return int.from_bytes(np.packbits(v,bitorder="little").tobytes(),"little")


def members(bits):
    while bits:
        b=bits & -bits
        yield b.bit_length()-1
        bits ^= b


def encode(Z):
    return (Z.astype(np.int32)//9+8) @ (17**np.arange(Z.shape[-1]))


def build():
    D=load()
    orbs=orbits()
    fy=frequency_orbits()
    arms=(1,3,5)
    spectra,pairs=catalogue()
    print("27-slices",len(pairs),flush=True)
    short=[]
    short_masks=[]
    for a in arms:
        parts,choose=cat(orbs,a)
        basis=np.zeros((20,16,81),np.int16)
        for i,o in enumerate(parts):
            basis[i].ravel()[o]=1
        short.append(choose@(basis[:,a]@C//2))
        short_masks.append((choose,parts))
    bits=(np.arange(65536)[:,None]>>np.arange(16))&1
    cols=(14-36*bits)@W
    cols=cols[np.all(cols%16==0,axis=1)]//16
    cols=cols[np.isin(cols[:,0],[-4,5])]
    tabs=[]; tags=[]; stags=[]; levels=[]
    for y,moves in fy:
        ys=sorted({min(j,int(NEG[j])) for j,_ in moves})
        tags.append(encode(spectra[:,ys]))
        stags.append([encode(S[:,ys]) for S in short])
        levels.append([{int(t):bitmap(st==t) for t in np.unique(st)} for st in stags[-1]])
        tab=defaultdict(set)
        for col in cols:
            if any(j==y and np.any(col!=col[perm]) for j,perm in moves):
                continue
            image=np.zeros((16,81),dtype=int)
            for j,perm in moves:
                image[perm,j]=col
            assert np.array_equal(image,image[:,NEG])
            keys=encode(image[[2,*arms]][:,ys]).tolist()
            if all(t in levels[-1][i] for i,t in enumerate(keys[1:])):
                tab[int(col[0]),keys[0]].add(tuple(keys[1:]))
        tabs.append(tab)
    zparts=[o for o in orbs if 0<o[0]<81]
    zeros=[]
    for flags in itertools.product(range(2),repeat=len(zparts)):
        row=np.zeros(81,dtype=np.int16)
        for bit,o in zip(flags,zparts):
            if bit:row[o]=1
        if row.sum()==32 and np.all(np.isin((row@C//2)[1:],[-4,5])):
            zeros.append(row)
    zeros.sort(key=lambda z:int(np.any(z!=D[0])))
    assert np.array_equal(zeros[0],D[0])
    print("zero fibres",len(zeros),"short-slice catalogues",list(map(len,short)),flush=True)
    return D,fy,orbs,short_masks,spectra,pairs,zeros,tags,stags,levels,tabs


def main(args):
    D,fy,orbs,short,spectra,pairs,zeros,tags,stags,levels,tabs=build()
    graphs=[]; class_ids={}
    def classify(V):
        A=adj(V)
        N=np.flatnonzero(A[0]); L=A[np.ix_(N,N)].astype(np.int16)
        tri=np.bincount((L@L)[L.astype(bool)],minlength=519).tobytes()
        if tri not in class_ids:class_ids[tri]=[]
        g=graph(V)
        for i in class_ids[tri]:
            if g.isomorphic_bliss(graphs[i],sh1="fl",sh2="fl"):return i
        index=len(graphs);graphs.append(g);class_ids[tri].append(index)
        save(V,f"full_class{index+1}.txt")
        print("class",index+1,"triangle maximum",np.flatnonzero(np.frombuffer(tri,dtype=np.int64))[-1],
              "automorphisms",g.count_automorphisms(sh="fl"),flush=True)
        return index
    classify(D);classify(dual(D))
    for zi,zero in enumerate(zeros):
        if zi>=args.zeros:break
        zf=zero@C//2
        feasible=np.ones(len(pairs),bool)
        records=[]
        for h,(y,_) in enumerate(fy):
            bytag={}
            for (z,t),domain in tabs[h].items():
                if z!=zf[y]:continue
                unary=[]
                for i in range(3):
                    u=0
                    for k in {k[i] for k in domain}:u |= levels[h][i][k]
                    unary.append(u)
                bytag[t]=(unary,domain)
            feasible &= np.isin(tags[h],list(bytag))
            records.append(bytag)
        nlabel=0; viable=0
        packed=[]
        indices=np.flatnonzero(feasible)
        print("zero",zi,"27-slices after column filters",len(indices),flush=True)
        # Visit the seed first as a positive control, then all other candidates.
        source=np.array_equal(zero,D[0])
        if source:
            anchor=np.flatnonzero(np.all(spectra[indices]==(D[2]@C//2),axis=1))
            assert len(anchor)==1
            indices=np.r_[indices[anchor],np.delete(indices,anchor)]
        visited=set()
        for l in indices:
            local=[r[int(t[l])] for r,t in zip(records,tags)]
            free=[(1<<2180)-1]*3
            for unary,_ in local:
                for i in range(3):free[i]&=unary[i]
                if not all(free):break
            if not all(free):continue
            viable+=1
            a,b,c=sorted(range(3),key=lambda i:free[i].bit_count())
            for ia in members(free[a]):
                fb,fc=free[b],free[c]
                allowed=[]
                for h,(_,dom) in enumerate(local):
                    ta=stags[h][a][ia]
                    dp=[(k[b],k[c]) for k in dom if k[a]==ta]
                    mb=mc=0
                    for tb,tc in dp:
                        mb |= levels[h][b][tb]; mc |= levels[h][c][tc]
                    fb &= mb;fc &= mc
                    if not fb or not fc:break
                    allowed.append(dp)
                if not fb or not fc:continue
                for ib in members(fb):
                    mc=fc
                    for h,dp in enumerate(allowed):
                        tb=stags[h][b][ib]
                        m=0
                        for v,t in dp:
                            if v==tb:m|=levels[h][c][t]
                        mc&=m
                        if not mc:break
                    for ic in members(mc):
                        V=np.zeros_like(D)
                        V[0]=zero
                        long_slice=(spectra[l].astype(int)@C//2)//81
                        assert long_slice.sum()==27
                        for o in orbs:
                            if o[0]//81==2:
                                V.ravel()[o]=long_slice[o[0]%81]
                        choices={a:ia,b:ib,c:ic}
                        for i,(choose,parts) in enumerate(short):
                            for bit,o in zip(choose[choices[i]],parts):
                                if bit:V.ravel()[o]=1
                        assert verify(V)[:3]==(518,202,210)
                        if args.archive:
                            packed.append(np.packbits(V.ravel()).tobytes())
                        # Isomorphism testing is needed only for the discovery
                        # of classes, independent of the exact labelled total.
                        if args.classify:
                            cl=classify(V)
                            visited.add(cl+1)
                        nlabel+=1
                        if args.target and len(graphs)>=args.target:
                            print("discovery stop at",len(graphs),"classes",flush=True)
                            return
        print("zero",zi,"viable 27-slices",viable,"verified labelled PDSs",nlabel,
              "graph classes",sorted(visited),flush=True)
        if args.archive:
            (OUT/f"labelled_zero{zi}.bin").write_bytes(b"".join(packed))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--zeros",type=int,default=100)
    p.add_argument("--target",type=int,default=0)
    p.add_argument("--classify",action="store_true")
    p.add_argument("--archive",action="store_true")
    main(p.parse_args())
