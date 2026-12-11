"""Release connection sets and graph6, retaining the existing fourteen class numbers."""
from pathlib import Path
import json, hashlib
from collections import Counter
from enumerate_pins import OUT,np
from pins_run import grp
from fourier import adj,dual
import pynauty
from igraph import Graph
old=OUT.parent/'nl15_extensions_20261211/m15'
release=OUT/'degree555'
def write_g6(A):
    j,k=np.tril_indices(len(A),-1)
    six=A[j,k].astype(np.uint8).reshape(-1,6)@np.array([32,16,8,4,2,1],np.uint8)+63
    return bytes((126,63,83,79))+six.tobytes()+b'\n'
def data(v):
    g=pynauty.Graph(1296,adjacency_dict={i:np.flatnonzero(row).tolist() for i,row in enumerate(v)})
    h=hashlib.sha256(pynauty.certificate(g)).hexdigest()
    a=pynauty.autgrp(g);order=int(round(a[1]*10**a[2]))
    return h,order
def main():
    release.mkdir(exist_ok=True)
    orig=json.loads((old/'manifest.json').read_text());indices={h:int(v['key'][-3:]) for h,v in orig.items()}
    manifest={};seeds=[]
    for file in sorted((OUT/'census555').glob('*.json'),key=lambda p:int(p.stem)):
        for n,masks in enumerate(json.loads(file.read_text())):
            D=np.array([[(int(h,16)>>j)&1 for j in range(81)] for h in masks],np.uint8)
            ed=dual(D.astype(int));pair=[]
            for side,E in enumerate([D,ed]):
                A=adj(E).astype(np.uint8);h,order=data(A)
                cid=indices.setdefault(h,len(indices)+1);name=f'class_{cid:03d}'
                if name not in manifest:
                    blob=write_g6(A)
                    (release/(name+'_555.g6')).write_bytes(blob)
                    np.savetxt(release/(name+'.txt'),np.flatnonzero(E),fmt='%d')
                    vs=[int.from_bytes(q,'little') for q in np.packbits(A,axis=1,bitorder='little')]
                    nbr=np.flatnonzero(E).tolist()
                    hist=Counter((vs[0]&vs[a]&vs[b]).bit_count() for i,a in enumerate(nbr) for b in nbr[:i] if vs[a]>>b&1)
                    assert sum(hist.values())==555*234//2
                    manifest[name]=dict(graph=name,sha256=hashlib.sha256(blob).hexdigest(),certificate_sha256=h,automorphisms=order,common_neighbor_maximum_on_triangle=max(hist),triangle_histogram=dict(sorted(hist.items())),pairs_checked=839160)
                pair.append(name)
            for i,c in enumerate(pair):
                if 'dual' in manifest[c]:assert manifest[c]['dual']==pair[1-i]
                manifest[c]['dual']=pair[1-i]
            seeds.append([int(file.stem),n,pair]);print(seeds[-1],flush=True)
    assert len({tuple(sorted(v['triangle_histogram'].items())) for v in manifest.values()})==len(manifest)
    assert set(indices)=={v['certificate_sha256'] for v in manifest.values()}
    (release/'verified.json').write_text(json.dumps([manifest[c] for c in sorted(manifest)],indent=2)+'\n')
    (release/'seeds.json').write_text(json.dumps(seeds,indent=2)+'\n')
if __name__=='__main__':main()
