"""Construct nontransitive 1296-point switches and distinguish them by local four-clique counts."""
from fibre_signs import D,ROOT,np,json,common,P,T,Counter,signs
import hashlib,itertools
from export555 import write_g6,data
from scan import H

BA=np.arange(1296)//81;TA=np.arange(1296)%81
DIFF=(T[:,None,:]-T[None,:,:])%3@[27,9,3,1]
BI=BA[:,None]^BA[None,:];TI=DIFF[np.ix_(TA,TA)]
def graph(X,n,w):
    y=((X.T.astype(int)@H*signs[w])@H).T
    side=T@P[n]%3!=0;cross=side[TA,None]!=side[None,TA]
    assert np.isin(y[:,side],[0,16]).all()
    A=np.where(cross,y[BI,TI]//16,X[BI,TI]).astype(np.uint8)
    return A,side[TA]
def q4(A,i):
    R=[int.from_bytes(r,'little') for r in np.packbits(A,axis=1,bitorder='little')]
    N=np.flatnonzero(A[i]).tolist()
    ct=sum((R[i]&R[x]&R[y]).bit_count() for j,x in enumerate(N) for y in N[:j] if R[x]>>y&1)
    assert ct%3==0
    return ct//3

def known():
    a={};p=D.parent/'open_construction_20261211b'
    for f in ['minimal518','aligned_hybrids']:
        for r in json.loads((p/f/'manifest.json').read_text()):
            L=[sum(int(k)*v for k,v in h.items())//3 for h in r['triangle_histograms']]
            hist=tuple(sorted((k,1296*v//len(L)) for k,v in Counter(L).items()))
            a[r['k'],hist]=r['graph']
    return a

def main():
    old=known();rows=[];seen=set();sources={k:dict(common(k)) for k in [518,555]}
    out=D/'switched';out.mkdir(exist_ok=True)
    for k,n,p,ws in json.loads((D/'fibre_signs.json').read_text()):
        if k not in sources:continue
        for w in ws:
            X=sources[k][n];A,side=graph(X,p,w)
            a,b=q4(A,0),q4(A,int(np.flatnonzero(side)[0]))
            if a==b:continue
            key=(k,tuple(sorted([(a,432),(b,864)])))
            if key in old or key in seen:continue
            seen.add(key)
            cid=f'switch_{k}_{len(rows)+1:03d}'
            blob=write_g6(A);(out/(cid+'.g6')).write_bytes(blob)
            row=dict(graph=cid,degree=k,source=n,normal=P[p].tolist(),negative=np.flatnonzero(signs[w]<0).tolist(),q4=[a,b],sha256=hashlib.sha256(blob).hexdigest())
            rows.append(row);(out/'manifest.json').write_text(json.dumps(rows,indent=2)+'\n')
            print(cid,n,p,w,a,b,flush=True)
    print('new graph counts',Counter(r['degree'] for r in rows),flush=True)
if __name__=='__main__':main()
