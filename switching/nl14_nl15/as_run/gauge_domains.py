"""Find the largest ternary quotient on which each Walsh switch may be chosen independently."""
from fibre_signs import D,np,json,P,T,common,eligible,Counter
from collections import defaultdict
def span(v):
    A={0};mult=np.array([27,9,3,1])
    for a in v:
        q=np.array([T[i] for i in A])
        A.update(map(int,((q+a)%3)@mult));A.update(map(int,((q-a)%3)@mult))
    return sorted(A)
def main():
    bits=2**np.arange(16);pj=P@np.array([27,9,3,1]);res=[];counts=Counter()
    for k in (518,555,592):
        for n,X in common(k):
            ms=(bits@X.astype(int))[pj]
            vals=[eligible(int(s)) for s in ms]
            V=np.array([a for a,b in vals]);C=np.array([b for a,b in vals])
            # Any nontrivial quotient has a hyperplane containing all invalid differences.
            for w in range(1,V.shape[1]):
                bad=~V[:,w]
                if bad.sum()>13:continue
                B=span(P[bad])
                if len(B)==81:continue
                ch=V[:,w]&C[:,w]&~np.isin(pj,B)
                if not ch.any():continue
                U=span(np.vstack((T[B],P[ch])));components=81//len(U)
                bitsfree=81//len(B)-components
                counts[k,len(B),bitsfree]+=1
                res.append(dict(k=k,source=n,gauge=w,bad_span=B,components=components,free=bitsfree))
    (D/'gauge_domains.json').write_text(json.dumps(res)+'\n');print('counts',sorted(counts.items()))
if __name__=='__main__':main()
