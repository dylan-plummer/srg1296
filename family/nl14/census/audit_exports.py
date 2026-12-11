"""Independently read the published-format connection sets and graph6 exports.

This checker imports no search modules. All-pairs counts use integer bit sets.
"""
import csv
import hashlib
import itertools
import json
from pathlib import Path
import zipfile
import numpy as np
import pynauty

OUT=Path(__file__).resolve().parent
ROOT=OUT.parents[2]


def elements(p,constant):
    result=[(0,0,0,0)]
    cur=(1,0,0,0)
    for _ in range(p**4-1):
        result.append(cur)
        a,b,c,d=cur
        cur=((-constant*d)%p,a,b,(c-d)%p)
    assert len(set(result))==p**4
    return result


def decode_g6(data):
    d=np.frombuffer(data.strip(),np.uint8).astype(int)-63
    assert d[0]==63 and 4096*d[1]+64*d[2]+d[3]==1296
    bits=np.unpackbits(d[4:].astype(np.uint8)[:,None],axis=1)[:,2:].ravel()
    A=np.zeros((1296,1296),np.uint8)
    ij=np.tril_indices(1296,-1)
    assert len(bits)==len(ij[0]) and set(bits)=={0,1}
    A[ij]=bits
    return A+A.T


def nauty(A):
    g=pynauty.Graph(1296,adjacency_dict={i:np.flatnonzero(row).tolist() for i,row in enumerate(A)})
    _,m,e,_,orbs=pynauty.autgrp(g)
    assert orbs==1
    return pynauty.certificate(g),int(m)*10**int(e)


def main():
    B=np.array(list(itertools.product(range(2),repeat=4)))
    T=np.array(list(itertools.product(range(3),repeat=4)))
    sigma=json.loads((ROOT/"srg1296/family/nl14/nl14_sigma.json").read_text())
    bcoords=B@np.array(sigma["F2"])%2
    tcoords=T@np.array(sigma["F3"])%3
    fields=[elements(2,1),elements(3,2)]
    bcode=[fields[0].index(tuple(b)) for b in bcoords]
    tcode=[fields[1].index(tuple(t)) for t in tcoords]
    # Location in the printed field coordinates of each difference in graph6 order.
    bdiff=np.array(bcode)[np.arange(16)[:,None]^np.arange(16)]
    tdiff=np.array(tcode)[((T[:,None,:]-T)%3)@np.array([27,9,3,1])]
    diff=(81*bdiff[:,None,:,None]+tdiff[None,:,None,:]).reshape(1296,1296)
    manifest=list(csv.DictReader((OUT/"graph_manifest.csv").open()))
    certificates={}
    paper=[nauty(decode_g6((ROOT/f"srg1296/graphs/srg1296_518_202_210_class{i}.g6").read_bytes()))[0] for i in (1,2)]
    edges=0
    with zipfile.ZipFile(OUT/"nl14_graphs.zip") as z:
        for row in manifest:
            i=int(row["class"])
            name=f"srg1296_518_202_210_class{i}"
            data=z.read(f"graphs/{name}.g6")
            assert hashlib.sha256(data).hexdigest()==row["graph6_sha256"]
            A=decode_g6(data)
            cl=z.read(f"connsets/{name}.txt").decode().splitlines()
            assert cl[0]=="1296 518 202 210"
            sel=np.zeros(1296,np.uint8)
            for line in cl[1:]:
                a,b=(0 if x=="-" else int(x)+1 for x in line.split())
                sel[81*a+b]=1
            assert sel.sum()==518 and not sel[0] and np.array_equal(sel[diff],A)
            bits=[int.from_bytes(np.packbits(r).tobytes(),"little") for r in A]
            neighbors=np.flatnonzero(A[0])
            counts={80:0,81:0}
            for ii,x in enumerate(neighbors):
                v=bits[0]&bits[x]
                for y in neighbors[:ii][A[x,neighbors[:ii]].astype(bool)]:
                    size=(v&bits[y]).bit_count()
                    if size in counts:counts[size]+=1
            assert all(counts[t]==int(row[f"triangles_with_{t}"]) for t in counts)
            for j,v in enumerate(bits):
                assert v.bit_count()==518
                assert all((v&w).bit_count()==(202 if edge else 210) for w,edge in zip(bits[:j],A[j,:j]))
            cert,aut=nauty(A)
            assert aut==int(row["aut_order"]) and cert not in certificates
            certificates[cert]=i
            if i<=2:assert cert==paper[i-1]
            edges+=1296*1295//2
            if i%10==0:print("independently checked",i,flush=True)
    assert len(manifest)==len(certificates)==80
    assert len({(r["triangles_with_80"],r["triangles_with_81"]) for r in manifest})==80
    print("all",edges,"unordered pairs checked, all graph6 agree with connection sets, 80 distinct nauty certificates",flush=True)


if __name__=="__main__":
    main()
