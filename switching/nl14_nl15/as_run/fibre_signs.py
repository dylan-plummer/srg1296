"""Find binary Walsh sign changes on families of ternary fibres."""
from sections import D,ROOT,np,json,common,P,T,Counter
import sys
sys.path.insert(0,str(ROOT/'srg1296'/'switching'))
from scan import eligible,signs
def main():
    out=[];bits=2**np.arange(16);inc=np.asarray(P)@T.T%3!=0
    Pidx=np.asarray(P)@[27,9,3,1]
    for k in [518,555,592]:
        counts=Counter()
        for n,X in common(k):
            m=(bits@X.astype(int))[Pidx];mset=np.unique(m)
            valid={int(s):eligible(int(s))[0] for s in mset}
            changed={int(s):eligible(int(s))[1] for s in mset}
            v=np.logical_and.reduce([valid[s] for s in mset])&np.logical_or.reduce([changed[s] for s in mset])
            if v.any():
                counts['arbitrary']+=1
                out.append((k,n,None,np.flatnonzero(v).tolist()))
            else:
                q=0
                for i,p in enumerate(P):
                    a=np.unique(m[inc[i,Pidx]])
                    v=np.logical_and.reduce([valid[s] for s in a])&np.logical_or.reduce([changed[s] for s in a])
                    if v.any():
                        out.append((k,n,i,np.flatnonzero(v).tolist()));q+=1
                counts['only hyperplane' if q else 'none']+=1
        print(k,counts,flush=True)
    (D/'fibre_signs.json').write_text(json.dumps(out)+'\n')
if __name__=='__main__':main()
