"""Transport every graph to GAP's four groups and verify every difference table."""
import csv
import gzip
from collections import Counter
from pathlib import Path
import subprocess
import tempfile
import numpy as np
from fourier import OUT


def gap_maps(tmp):
    prefix=(OUT/"carrier_input_source.g").read_text().split("for w in words")[0]
    script=tmp/"maps.g"
    script.write_text(prefix+'''
SetPrintFormattingStatus("*stdout*",false);;
for j in [1..Length(words)] do
 G:=Group(gens{words[j]});; id:=IdGroup(G);; S:=SmallGroup(id[1],id[2]);;
 phi:=IsomorphismGroups(S,G);; el:=Elements(S);;
 pts:=List(el,x->Image(phi,x));; pts:=List(pts,g->(1^g-1)*81+17^g-17);;
 if Size(Set(pts))<>1296 then Error("nonregular"); fi;
 Print("MAP ",id[2]," ",JoinStringsWithSeparator(List(pts,String)," "),"\n");
od;
for id in [3061,3321,3608,3609] do
 S:=SmallGroup(1296,id);; el:=Elements(S);; dict:=NewDictionary(One(S),true);;
 for i in [1..1296] do AddDictionary(dict,el[i],i-1); od;
 # Right multiplication by b^-1. Short words in pc generators build all
 # rows of the difference table independently of the graph actions.
 gen:=GeneratorsOfGroup(S);;
 for g in gen do
  coords:=List(el,b->LookupDictionary(dict,g*b));;
  Print("LEFT ",id," ",JoinStringsWithSeparator(List(coords,String)," "),"\n");
 od;
 inv:=List(el,b->LookupDictionary(dict,b^-1));;
 Print("INV ",id," ",LookupDictionary(dict,One(S))," ",JoinStringsWithSeparator(List(inv,String)," "),"\n");
od;
QUIT;
'''.replace('"\n"','"\\n"'))
    r=subprocess.run([str(Path.home()/".conda/envs/srg/bin/gap"),"-A","-q","-b",str(script)],
                     text=True,capture_output=True,check=True)
    maps=[];gen={};inv={}
    for line in r.stdout.splitlines():
        mode,gid,s=line.split(" ",2)
        v=np.fromstring(s,sep=" ",dtype=np.int16)
        if mode=="MAP":maps.append((int(gid),v))
        elif mode=="LEFT":gen.setdefault(int(gid),[]).append(v)
        elif mode=="INV":inv[int(gid)]=v
    assert len(maps)==13 and len(inv)==4, (r.stderr,r.stdout[-500:])
    return maps,gen,inv


def main():
    with tempfile.TemporaryDirectory() as t:
        maps,gens,invs=gap_maps(Path(t))
    mats={}
    for gid in gens:
        e,*rest=invs[gid]
        inv=np.array(rest,dtype=np.int16)
        assert np.array_equal(inv[inv],np.arange(1296))
        mat=np.empty((1296,1296),dtype=np.int16)
        mat[e]=inv
        seen={int(e)};ls=[int(e)]
        for a in ls:
            for g in gens[gid]:
                c=int(g[a])
                if c not in seen:
                    mat[c]=g[mat[a]]
                    ls.append(c);seen.add(c)
        assert len(ls)==1296 and np.all(mat.diagonal()==e)
        mats[gid]=(e,inv,mat)
    graphs=np.unpackbits(np.fromfile(OUT/"graph_representatives.bin",np.uint8).reshape(-1,162),axis=1)
    summaries=Counter()
    with gzip.open(OUT/"all_verified_pds.csv.gz","wt") as f:
        w=csv.writer(f);w.writerow(("n","gid","k","lam","mu","graph_class","regular_action","pds_set"))
        for j,V in enumerate(graphs,1):
            for i,(gid,p) in enumerate(maps,1):
                e,inv,mat=mats[gid]
                sel=V[p]
                D=np.flatnonzero(sel)
                assert len(D)==518 and not sel[e] and np.array_equal(sel[inv],sel)
                expected=np.where(sel,202,210);expected[e]=518
                assert np.array_equal(np.bincount(mat[np.ix_(D,D)].ravel(),minlength=1296),expected)
                w.writerow((1296,gid,518,202,210,j,i," ".join(map(str,D))))
                summaries[gid]+=1
    print("all regular PDSs independently difference-checked",sum(summaries.values()),dict(summaries),flush=True)


if __name__=="__main__":
    main()
