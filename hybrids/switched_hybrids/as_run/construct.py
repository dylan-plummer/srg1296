"""Apply an independent orthogonal binary switch to the coset replacement graphs."""
from pathlib import Path
from itertools import product
from collections import Counter
from hashlib import sha256
import json,sys
import numpy as np
import pynauty
D=Path(__file__).resolve().parent;OLD=D.parent/'open_construction_20261211b'
sys.path.insert(0,str(D.parents[1]/'srg1296/switching'))
from scan import eligible,signs,H
T=np.array(list(product(range(3),repeat=4)))
axes=[t for t in T[1:] if t[np.flatnonzero(t)[0]]==1]
idx=np.tril_indices(1296,-1)
def read(path):
    raw=np.frombuffer(path.read_bytes()[4:-1],np.uint8)-63
    A=np.zeros((1296,1296),np.uint8)
    A[idx]=((raw[:,None]>>np.arange(5,-1,-1))&1).ravel()
    return A+A.T
def write(A):
    v=(A[idx].reshape(-1,6)@np.array([32,16,8,4,2,1],np.uint8))+63
    return b'~?SO'+v.tobytes()+b'\n'
def graph_data(A):
    g=pynauty.Graph(1296,adjacency_dict={i:np.flatnonzero(row).tolist() for i,row in enumerate(A)})
    _,o,e,orbits,_=pynauty.autgrp(g)
    return sha256(pynauty.certificate(g)).hexdigest(),int(round(o*10**e)),orbits
def palette(A):
    B=A.reshape(16,81,16,81).transpose(1,3,0,2)
    raw,labels=np.unique(np.packbits(B.reshape(6561,256),axis=1),axis=0,return_inverse=True)
    return np.unpackbits(raw,axis=1).reshape(-1,16,16).astype(np.int16),labels.reshape(81,81)
def transforms(B,C,W,cut):
    # Off-diagonal blocks from switched to unswitched sites must be binary after left multiplication.
    cross=np.unique(C[np.ix_(cut,~cut)])
    inner=np.unique(C[np.ix_(cut,cut)])
    diag=np.unique(C.diagonal()[cut])
    bits=1<<np.arange(16)
    valid=np.ones(len(signs),bool)
    for mask in np.unique(bits@B[cross]):
        valid&=eligible(int(mask))[0]
    for i in np.flatnonzero(valid)[1:]:
        left=W[i]@B[cross]
        assert np.isin(left,[0,16]).all()
        double=(W[i]@B[inner])@W[i]
        if not np.isin(double,[0,256]).all():continue
        if np.any(((W[i]@B[diag])@W[i]).diagonal(axis1=1,axis2=2)):continue
        if np.array_equal(left//16,B[cross]) and np.array_equal(double//256,B[inner]):continue
        lefts=np.zeros_like(B);lefts[cross]=left//16
        ins=np.zeros_like(B);ins[inner]=double//256
        block=B[C].copy()
        block[np.ix_(cut,~cut)]=lefts[C[np.ix_(cut,~cut)]]
        block[np.ix_(~cut,cut)]=block[np.ix_(cut,~cut)].transpose(1,0,3,2)
        block[np.ix_(cut,cut)]=ins[C[np.ix_(cut,cut)]]
        yield int(i),block.transpose(2,0,3,1).reshape(1296,1296).astype(np.uint8)
def main():
    W=(H[None,:,:]*signs[:,None,:])@H
    sources=sorted(OLD.glob('aligned_hybrids/*.g6'))+sorted(OLD.glob('minimal518/*.g6'))
    known=set()
    for s in sources:known.add(graph_data(read(s))[0])
    for j in json.loads((D.parent/'mathieu_matching_20261211/automorphisms.json').read_text()):
        known.add(j.get('certificate',j.get('certificate_sha256')))
    out=[];seen=set();counts=Counter()
    for src in sources:
        A=read(src);k=int(A[0].sum());B,C=palette(A)
        for axis in axes:
            cut=T@axis%3==0
            for gauge,G in transforms(B,C,W,cut):
                # (G diagonal and symmetry are also checked by the release verifier.)
                cert,order,orbits=graph_data(G)
                if cert in known or cert in seen:continue
                seen.add(cert)
                multiplicities=sorted(Counter(orbits).values())
                if len(multiplicities)<=2:continue
                name=f'mixed_{k}_{counts[k]+1:03d}'
                blob=write(G);(D/(name+'.g6')).write_bytes(blob)
                r=dict(name=name,degree=k,donor=src.stem,axis=axis.tolist(),gauge=gauge,
                       negative=np.flatnonzero(signs[gauge]<0).tolist(),automorphisms=order,
                       orbit_sizes=multiplicities,certificate=cert,sha256=sha256(blob).hexdigest())
                out.append(r);counts[k]+=1;print(name,src.stem,order,multiplicities,flush=True)
            if counts[k]>=12:break
        if out:(D/'manifest.json').write_text(json.dumps(out,indent=2)+'\n')
        print('source',src.stem,'counts',dict(counts),flush=True)
        if all(counts[x]>=12 for x in (518,555,592)):break
if __name__=='__main__':main()
