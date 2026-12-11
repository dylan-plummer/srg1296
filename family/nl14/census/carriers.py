"""Classify regular subgroups inside the checked affine automorphism groups."""
import itertools
import json
from collections import Counter
import numpy as np
from fourier import DATA,IDX,OUT,TWO,THREE,action,load,dual
from switches import subspaces


def groups(D,contragredient=False):
    mats=np.loadtxt(DATA/"stab_mats.txt",dtype=int).reshape(4,4,4)
    generators=[action(a,b).ravel() for a,b in [(mats[0],mats[1]),(mats[2],mats[3])]]
    if contragredient:
        # Replace both factors by inverse-transpose; integer inverse of permutation actions.
        generators=[np.argsort(action(a.T,b.T).ravel()) for a,b in
                    [(mats[0],mats[1]),(mats[2],mats[3])]]
    K=[np.arange(1296)];idx={tuple(K[0]):0}
    for g in K:
        for h in generators:
            c=g[h]; t=tuple(c)
            if t not in idx:idx[t]=len(K);K.append(c)
    assert len(K)==12 and all(np.array_equal(D.ravel()[perm],D.ravel()) for perm in K)
    mult=np.array([[idx[tuple(g[h])] for h in K] for g in K])
    inv=np.argmin(mult,axis=1)
    def close(gs):
        H=[0]
        for h in H:
            for g in gs:
                t=int(mult[h,g])
                if t not in H:H.append(t)
        return tuple(sorted(H))
    subs={close(()):()};todo=list(subs)
    for H in todo:
        for g in range(1,12):
            if g not in H:
                gen=(*subs[H],g); L=close(gen)
                if L not in subs:subs[L]=gen;todo.append(L)
    nd=[]; solutions={}
    B=list(subspaces(TWO,2));T=list(subspaces(THREE,3))
    for U,X,P in B:
        for V,Y,Q in T:
            h=len(X)*len(Y)
            if 12%h:continue
            N=IDX[U[:,None],V].ravel()
            nq=len(Y)
            parts=IDX[X[:,None,:,None],Y[None,:,None,:]].reshape(h,-1)
            reps=parts[:,0]
            qmap=np.empty(1296,int);qmap[parts]=np.arange(h)[:,None]
            assert not qmap[N].any()
            rho=np.array([qmap[g[reps]] for g in K])
            allowed={i for i,g in enumerate(K) if not qmap[g[N]].any()}
            add=(nq*P[:,None,:,None]+Q[None,:,None,:]).reshape(h,h)
            minus=np.argmin(add,axis=1)
            ni=len(nd)
            nd.append((N,qmap,reps,add,minus))
            for H,gs in subs.items():
                if len(H)!=h or not allowed.issuperset(H):continue
                for starts in itertools.product(range(h),repeat=len(gs)):
                    c={0:0}; queue=[0];valid=True
                    for a in queue:
                        for g,u in zip(gs,starts):
                            b=int(mult[a,g]);v=int(add[c[a],rho[a,u]])
                            if b not in c:c[b]=v;queue.append(b)
                            elif c[b]!=v:valid=False;break
                        if not valid:break
                    if valid and len(set(c.values()))==h:
                        solutions[(ni,H,tuple(c[t] for t in H))]=(gs,starts)
    lookup={tuple(sorted(n[0])):i for i,n in enumerate(nd)}
    unseen=set(solutions); reps_found=[]
    while unseen:
        root=min(unseen);ni,H,c=root
        N,qmap,reps,add,minus=nd[ni]
        conj=set()
        for i,g in enumerate(K):
            ni2=lookup[tuple(sorted(g[N]))]
            _,qm2,r2,ad2,mi2=nd[ni2]
            moved={int(mult[mult[i,z],inv[i]]):int(qm2[g[reps[u]]]) for z,u in zip(H,c)}
            H2=tuple(sorted(moved))
            for t in range(len(r2)):
                vals=tuple(int(ad2[ad2[t,moved[z]],mi2[qm2[K[z][r2[t]]]]]) for z in H2)
                conj.add((ni2,H2,vals))
        assert conj <= unseen
        unseen-=conj
        gs,starts=solutions[root]
        # Small generating set for N, followed by affine lifts of generators of H.
        picked=[];span={0}
        for u in sorted(N):
            if u in span:continue
            picked.append(int(u));old=span.copy()
            for a in range(1,6):span.update(int(SUM[v,MULT[a,u]]) for v in old)
        assert span==set(N)
        aG=[(x,0) for x in picked]+[(int(reps[y]),g) for g,y in zip(gs,starts)]
        action_info=[int(c[H.index(z)]) for z in H]
        reps_found.append(dict(quotient_order=len(H),conjugacy_size=len(conj),
                               generators=aG,quotient_stabilizer=H,quotient_values=action_info))
    return K,reps_found,len(solutions)


tadd=((THREE[:,None,:]+THREE)%3)@[27,9,3,1]
SUM=(81*(np.arange(16)[:,None]^np.arange(16))[:,None,:,None]+tadd[None,:,None,:]).reshape(1296,1296)
MULT=[np.zeros(1296,dtype=int)]
for _ in range(5):MULT.append(SUM[MULT[-1],np.arange(1296)])
MULT=np.array(MULT)


def main():
    for name,D in (("source",load()),("dual",dual(load()))):
        K,data,total=groups(D,name=="dual")
        print(name,"regular subgroups",total,"conjugacy classes",len(data),
              "by order of image",Counter(r["quotient_order"] for r in data),flush=True)
        (OUT/f"carriers_{name}.json").write_text(json.dumps(data,indent=1)+"\n")
        keys=sorted({(x,g) for d in data for x,g in d["generators"]})
        perms=[]
        for x,g in keys:
            f=SUM[x,K[g]]
            perms.append((f[::81]//81+1).tolist()+(f[:81]%81+17).tolist())
        words=[[keys.index((x,g))+1 for x,g in d["generators"]] for d in data]
        (OUT/f"carrier_input_{name}.g").write_text(
            "gens:=List("+str(perms)+",PermList);;\nwords:="+str(words)+";;\n"
            "for w in words do G:=Group(gens{w});; if Size(G)<>1296 then Error(\"order\"); fi;"
            "Print(IdGroup(G)[2],\"\\n\"); od; QUIT;\n")


if __name__=="__main__":
    main()
