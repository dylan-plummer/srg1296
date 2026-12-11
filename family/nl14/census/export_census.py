"""Export one representative per linear-normalizer orbit and match Fourier duals."""
import csv
import hashlib
import json
import zipfile
from collections import Counter
import numpy as np
import igraph
from fourier import C, DATA, IDX, OUT, THREE, TWO, action, adj, dual, load, verify
from normalizer import intertwiners, normalizer


def dual_transport():
    s2,s3,t2,t3=np.loadtxt(DATA/"stab_mats.txt",dtype=int).reshape(4,4,4)
    maps=[]
    for p,s,t in ((2,s2,t2),(3,s3,t3)):
        maps.append(intertwiners((s@s).T%p,np.linalg.matrix_power(t,3).T%p,s,t,p)[0])
    return action(*maps).ravel()


def g6(A):
    n=len(A);ij=np.tril_indices(n,-1)
    bits=A[ij].astype(np.uint8)
    body=np.pad(bits,(0,(-len(bits))%6)).reshape(-1,6)@np.array([32,16,8,4,2,1],np.uint8)
    return bytes([126,63+(n>>12),63+((n>>6)&63),63+(n&63)])+(body+63).tobytes()+b"\n"


def powers(p,poly):
    v=(1,0,0,0); maps={}
    for i in range(p**4-1):
        maps[v]=i
        v=tuple((x-v[-1]*z)%p for x,z in zip((0,*v[:-1]),poly))
    assert len(maps)==p**4-1
    maps[(0,0,0,0)]=-1
    return maps


def main():
    sel,perms=normalizer()
    source=load()
    trans=dual_transport()
    def star(V):
        G=np.zeros(1296,dtype=np.uint8)
        G[trans]=dual(V).ravel()
        return G.reshape(16,81)
    def key(V):return np.packbits(V.ravel()[sel]).tobytes()
    labels={}; reps=[]
    def add(V):
        idx=len(reps)+1
        if key(V) in labels:return
        reps.append(V)
        var=V.ravel()[sel]
        images=set(map(bytes,np.packbits(var[perms],axis=1)))
        assert labels.keys().isdisjoint(images)
        for im in images:labels[im]=idx
    add(source);add(star(source))
    # Preserve the identifiers of the first three novel witnesses in the discovery log.
    for i in range(3,6):
        V=np.zeros(1296,dtype=np.uint8)
        V[np.loadtxt(OUT/f"full_class{i}.txt",dtype=int)]=1
        add(V.reshape(16,81))
    for packed in np.fromfile(OUT/"labelled_zero0.bin",dtype=np.uint8).reshape(-1,162):
        add(np.unpackbits(packed).reshape(16,81))
    assert len(reps)==80 and len(labels)==34560
    (OUT/"graph_representatives.bin").write_bytes(b"".join(np.packbits(V.ravel()).tobytes() for V in reps))
    print("linear orbits",len(reps),"labelled connection sets",len(labels),
          "orbit sizes",Counter(Counter(labels.values()).values()),flush=True)
    mates=[labels[key(star(V))] for V in reps]
    assert all(mates[j-1]==i for i,j in enumerate(mates,1))
    counts=Counter(mates[i-1]==i for i in range(1,len(reps)+1))
    print("duality fixed",counts[True],"unordered nontrivial pairs",counts[False]//2,flush=True)
    change=json.loads((DATA/"nl14_sigma.json").read_text())
    f2,f3=np.array(change["F2"]),np.array(change["F3"])
    ml=powers(2,(1,0,0,1));mr=powers(3,(2,0,0,1))
    left=[ml[tuple(v)] for v in TWO@f2%2]
    right=[mr[tuple(v)] for v in THREE@f3%3]
    manifest=[]; hists={}
    with zipfile.ZipFile(OUT/"nl14_graphs.zip","w",zipfile.ZIP_DEFLATED) as out:
        for i,V in enumerate(reps,1):
            assert verify(V)[:3]==(518,202,210)
            A=adj(V)
            N=np.flatnonzero(A[0]);L=A[np.ix_(N,N)].astype(np.int16)
            tri=np.bincount((L@L)[L.astype(bool)],minlength=519)
            # An unordered triangle through zero occurs twice in this histogram.
            tri//=2
            hists[i]=tuple(map(int,tri))
            g=igraph.Graph.Adjacency(A.tolist(),mode="undirected")
            size=g.count_automorphisms(sh="fl")
            data=g6(A)
            out.writestr(f"graphs/srg1296_518_202_210_class{i}.g6",data)
            rows=sorted((left[a],right[b]) for a,b in zip(*np.nonzero(V)))
            assert len(rows)==518
            txt="1296 518 202 210\n"+"".join(f"{a if a>=0 else '-'} {b if b>=0 else '-'}\n" for a,b in rows)
            out.writestr(f"connsets/srg1296_518_202_210_class{i}.txt",txt)
            manifest.append((i,mates[i-1],size,int(np.flatnonzero(tri)[-1]),int(tri[80]),int(tri[81]),hashlib.sha256(data).hexdigest()))
    assert len({(r[4],r[5]) for r in manifest})==80
    with (OUT/"graph_manifest.csv").open("w") as f:
        w=csv.writer(f);w.writerow(("class","dual_class","aut_order","triangle_max","triangles_with_80","triangles_with_81","graph6_sha256"));w.writerows(manifest)
    with (OUT/"triangle_histograms.csv").open("w") as f:
        w=csv.writer(f);w.writerow(("class","common_neighbors","triangles_through_vertex"))
        for i,h in hists.items():
            w.writerows((i,k,v) for k,v in enumerate(h) if v)
    # Packed source-coordinate representatives retain the same affine stabilizer
    # for the independent nonabelian export.
    print("distinct triangle histograms",len(set(hists.values())),
          "automorphism orders",Counter(row[2] for row in manifest),flush=True)


if __name__=="__main__":
    main()
