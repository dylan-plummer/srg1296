"""Classify all choices of nine binary-fibre switches on one source per degree."""
from switch_graphs import D,ROOT,common,np,json,H,signs,BI,TI,TA,T,DIFF,Counter,q4,write_g6,data
from hashlib import sha256
from itertools import product
def classes(subgroup):
    sub=T[subgroup];mult=np.array([27,9,3,1])
    ids=np.full(81,-1);reps=[]
    for i in range(81):
        if ids[i]>=0:continue
        idx=((sub+T[i])%3)@mult;ids[idx]=len(reps);reps.append(i)
    return ids,np.array(reps)
def quotient_masks(ids,reps):
    m=len(reps);un=set(range(1<<m));full=(1<<m)-1
    for mask in range(1<<m):
        if mask not in un:continue
        orbit=set()
        for r in reps:
            for sg in [1,-1]:
                perm=ids[((T[r]+sg*T[reps])%3)@[27,9,3,1]]
                a=sum(1<<int(x) for j,x in enumerate(perm) if mask>>j&1)
                orbit.update((a,full^a))
        un-=orbit
        yield mask,len(orbit)
def main():
    domains=json.loads((D/'gauge_domains.json').read_text());out=[];place=D/'plane_switches';place.mkdir(exist_ok=True)
    for k in (518,555):
        d=next(c for c in domains if c['k']==k and len(c['bad_span'])==9)
        n=d['source'];w=d['gauge'];X=dict(common(k))[n]
        Y=((X.T.astype(int)@H*signs[w])@H).T
        ids,reps=classes(d['bad_span']);assert len(reps)==9
        assert np.isin(Y[:,ids!=0],[0,16]).all()
        Y=(Y//16).astype(np.uint8)[BI,TI];A=X[BI,TI].astype(np.uint8)
        hists={};seen={};masks=0
        for mask,s in quotient_masks(ids,reps):
            masks+=s
            bits=(mask>>ids[TA])&1;G=np.where(bits[:,None]!=bits,A*0+Y,A)
            hist=Counter(q4(G,int(i)) for i in reps)
            key=tuple(sorted(hist.items()))
            cert,aut=data(G)
            if key in hists and cert not in hists[key]:print('same histogram, different class',k,mask,flush=True)
            hists.setdefault(key,set()).add(cert)
            if cert in seen:
                seen[cert]['equivalent_masks'].append(mask);seen[cert]['masks_count']+=s;continue
            row=dict(degree=k,source=n,gauge=w,negative=np.flatnonzero(signs[w]<0).tolist(),subgroup=d['bad_span'],mask=mask,equivalent_masks=[mask],masks_count=s,certificate=cert,automorphisms=aut,q4={a:b*144 for a,b in hist.items()})
            name=f'plane_{k}_{len(seen):02d}';row['graph']=name;blob=write_g6(G);row['sha256']=sha256(blob).hexdigest()
            (place/(name+'.g6')).write_bytes(blob);seen[cert]=row
            print(k,mask,name,aut,len(hist),flush=True)
        assert masks==512
        out.extend(seen.values());(place/'manifest.json').write_text(json.dumps(out,indent=2)+'\n')
        print('degree',k,'fully classified labelled cuts',masks,'classes',len(seen),flush=True)
if __name__=='__main__':main()
