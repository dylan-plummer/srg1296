# Run from the construction directory after build.py.
G:=SmallGroup(1296,3609);; el:=Elements(G);;
b:=MinimalGeneratingSet(SylowSubgroup(G,2));; t:=MinimalGeneratingSet(SylowSubgroup(G,3));;
xb:=List(Tuples([0,1],4),v->Product([1..4],i->b[i]^v[i]));;
yt:=List(Tuples([0,1,2],4),v->Product([1..4],i->t[i]^v[i]));;
f:=Flat(List(xb,x->List(yt,y->Position(el,x*y))));;
if Size(Set(f))<>1296 then Error("basis");fi;
out:=OutputTextFile("abelian_pds.csv",false);; SetPrintFormattingStatus(out,false);;
AppendTo(out,"n,gid,k,lam,mu,graph_class,pds_set\n");
dict:=NewDictionary(One(G),true);; for j in [1..1296] do AddDictionary(dict,el[j],j);od;
for j in [1,2] do
 file:=["seed_indices.txt","dual_indices.txt"][j];;
 ix:=List(Filtered(SplitString(StringFile(file)," \n\r\t"),s->Length(s)>0),Int);;
 pos:=Set(f{ix+1});; dset:=el{pos};;
 if Size(dset)<>555 or One(G) in dset or Set(dset,x->x^-1)<>Set(dset) then Error("set");fi;
 counts:=List([1..1296],i->0);;
 for a in dset do for c in dset do i:=LookupDictionary(dict,a*c^-1);;counts[i]:=counts[i]+1;od;od;
 if counts[Position(el,One(G))]<>555 or Set(counts{pos})<>[234] or
    Set(counts{Difference([1..1296],Concatenation(pos,[Position(el,One(G))]))})<>[240] then Error("difference counts");fi;
 AppendTo(out,"1296,3609,555,234,240,",j,",",JoinStringsWithSeparator(List(pos-1,String)," "),"\n");
 Print("class ",j," SmallGroup(1296,3609): every one of 308025 ordered differences counted and checked\n");
od;
CloseStream(out);QUIT;
