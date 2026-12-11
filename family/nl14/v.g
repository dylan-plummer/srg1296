D := List(SplitString(StringFile("D.txt")," \n"), Int);; D := Filtered(D, x->x<>fail);;
G := SmallGroup(1296,3609);; Print(StructureDescription(G), " abelian=", IsAbelian(G), " inv=", AbelianInvariants(G), "\n");
e := Elements(G);;
S := Set(e{D+1});; Print("size ", Size(S), " identity in S: ", One(G) in S, " symmetric: ", Set(S, x->x^-1)=S, "\n");
cnt := Collected(List(Filtered(e, g->g<>One(G)), g -> [g in S, Number(S, s -> s*g^-1 in S)]));
Print(cnt, "\n");
QUIT;
