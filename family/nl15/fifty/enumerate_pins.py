"""Enumerate all physical solutions of a pinned primal/dual join, blocking each full primal assignment."""
from pathlib import Path
import sys
OUT=Path(__file__).resolve().parent
sys.path.insert(0,str(OUT.parent/'open_srg_20261211'))
from junction import *
def all_completions(m,r,n,limit,stats=False,pinned=None,cap=256,table_solver=None):
    i,zi,h,bs,ts=r
    z,_=cases_cached(m)[zi]
    q,axis=binary_cached(m)
    qs=W@np.r_[37*m,m-36*(q[1:]%2)]//16
    B,T=elements(bs,ts);I2=(TWO[1:]@TWO[1:].T)%2==0
    U=np.array([contragredient(t,INC) for t in T])
    E=np.array([np.r_[0,1+contragredient(b[1:]-1,I2)] for b in B])
    Z,N=bits(z),bits(n)
    tabs=[mtables(m,B,T,U,q,Z,N),mtables(m,E,U,T,qs,N,Z)]
    if any(len(t['coeff'])==0 for side in tabs for t in side):return 'EMPTY_COLUMN',0
    col=[t for side in tabs for t in side]
    row=[]
    # For every slice and frequency orbit, produce the common state which
    # links the complete slice to the local allowed character column.
    for side,(bg,tg,Q) in enumerate([(B,T,q),(E,U,qs)]):
        for o in orbits(bg,16)[1][1:]:
            a=o[0]
            ms=fixed_masks(int(Q[a]),tg[bg[:,a]==a].astype(np.int8).tobytes())
            if pinned and (side,a) in pinned:
                ms=ms[ms==pinned[side,a]]
            descriptors=[]
            for cs in (side,1-side):
                spectral=(cs==side)
                cum=0 if cs==0 else len(tabs[0])
                for cj,t in enumerate(tabs[cs]):
                    J=np.array(t['orbit'])
                    coords=U if cs==0 else T
                    ids=[np.flatnonzero(coords[:,J[0]]==y)[0] for y in J]
                    labels=np.array([np.flatnonzero(bg[j]==a)[0] for j in ids])
                    vect=(t['coeff']//9 if spectral else t['mask'])[:,labels]
                    values=sig(vect,not spectral)
                    descriptors.append((cum+cj,J,spectral,values))
            # Apply the most restrictive tests first and cap temporary array sizes.
            descriptors.sort(key=lambda d:len(np.unique(d[3]))**(1/len(d[1])))
            for k,J,sp,cv in descriptors:
                if not len(ms):return 'EMPTY_SLICE',0
                chunks=[]
                vv=np.unique(cv)
                for lo in range(0,len(ms),32768):
                    b=ms[lo:lo+32768]
                    if sp:
                        val=3*np.bitwise_count(b[:,None]&planes[J]).astype(np.int16)-int(Q[a]//2)+int(Q[a]%2)
                        x=sig(val//9,False)
                    else:x=sig(((b[:,None]>>J.astype(np.uint64))&1).astype(np.int8),True)
                    chunks.append(b[np.isin(x,vv)])
                ms=np.concatenate(chunks)
            if not len(ms):return 'EMPTY_SLICE',0
            vals={}
            descriptors.sort(key=lambda d:d[0])
            for k,J,sp,cv in descriptors:
                if sp:
                    val=3*np.bitwise_count(ms[:,None]&planes[J]).astype(np.int16)-int(Q[a]//2)+int(Q[a]%2)
                    x=sig(val//9,False)
                else:x=sig(((ms[:,None]>>J.astype(np.uint64))&1).astype(np.int8),True)
                vals[k]=(x,cv)
            row.append((side,a,ms,vals))
    # Arc consistency on equality of orbit codes.
    R=[np.arange(len(x[2])) for x in row]
    K=[np.arange(len(t['mask'])) for t in col]
    for iteration in range(100):
        total=sum(map(len,R))+sum(map(len,K))
        for j,(_,_,_,v) in enumerate(row):
            for k,(rv,cv) in v.items():
                R[j]=R[j][np.isin(rv[R[j]],np.unique(cv[K[k]]))]
                if not len(R[j]):return 'ARC_EMPTY',0
                K[k]=K[k][np.isin(cv[K[k]],np.unique(rv[R[j]]))]
                if not len(K[k]):return 'ARC_EMPTY',0
        if sum(map(len,R))+sum(map(len,K))==total:break
    sizes=list(map(len,R));sc=list(map(len,K))
    if stats:print('domains',sizes,sc,flush=True)
    # SAT support encoding. Choose one value per variable. A state in
    # either adjacent catalogue implies that same state on the common edge.
    # SAT large row tables are replaced by exact coordinate constraints below.
    if table_solver is not None:
        return table_solver(m,row,col,R,K,Z,q,B,T,limit)
    if max(sizes)>7000 or sum(sizes)>18000:return 'LARGE',sum(sizes)
    nextid=0
    def ids(n):
        nonlocal nextid
        ans=list(range(nextid+1,nextid+n+1));nextid+=n;return ans
    with Solver(name='cadical195') as sat:
        def one(n):
            nonlocal nextid
            xs=ids(n)
            sat.add_clause(xs)
            if n>1:
                cnf=CardEnc.atmost(xs,1,top_id=nextid,encoding=EncType.seqcounter)
                nextid=cnf.nv;sat.append_formula(cnf.clauses)
            return np.array(xs)
        rr=[one(len(x)) for x in R];cc=[one(len(x)) for x in K]
        for j,(_,_,_,v) in enumerate(row):
            for k,(rv,cv) in v.items():
                p=rv[R[j]];d=cv[K[k]];dom=np.unique(p)
                if len(dom)==1:continue
                flags=one(len(dom))
                for val,flag in zip(dom,flags):
                    ra=rr[j][p==val].tolist();ca=cc[k][d==val].tolist()
                    sat.add_clause([-int(flag),*ra]);sat.add_clause([-int(flag),*ca])
                    for lit in ra+ca:sat.add_clause([-lit,int(flag)])

        out=[]
        while len(out)<cap:
            sat.conf_budget(limit)
            ok=sat.solve_limited()
            if ok is not True:return ('UNSAT' if ok is False else 'LIMIT'),out
            model=set(sat.get_model());chosen=[]
            D=np.zeros((16,81),int);J=P@[27,9,3,1]
            D[0,J]=Z;D[0,NEG[J]]=Z;D[:,0]=q%2
            for j,(side,a,ms,_) in enumerate(row):
                if side:continue
                x=next(ix for ix,lit in enumerate(rr[j]) if lit in model)
                chosen.append(int(rr[j][x]))
                mask=bits(int(ms[R[j][x]]))
                for b,t in zip(B,T):
                    D[b[a],J[t]]=mask;D[b[a],NEG[J[t]]]=mask
            assert verify(D)[:3]==(37*m,m*m+3*m-36,m*(m+1))
            out.append(D)
            sat.add_clause([-lit for lit in chosen])
        return 'CAP',out
