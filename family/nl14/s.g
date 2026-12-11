D := List(SplitString(StringFile("D.txt")," \n"), Int);; D := Filtered(D, x->x<>fail);;
G := SmallGroup(1296,3609);; e := Elements(G);; S := Set(e{D+1});;
P := SylowSubgroup(G,2);; Q := SylowSubgroup(G,3);;
pe := Elements(P);; qe := Elements(Q);;
# slices over P
sl := List(pe, p -> Filtered(qe, q -> p*q in S));;
# char spectrum of a subset X of Q: values sum over x of chi(x)
irrQ := Irr(CharacterTable(Q));;
spec := X -> Collected(List(irrQ{[2..Length(irrQ)]}, c -> Sum(X, x -> x^c)));;
Print("slice sizes over C2^4: ", Collected(List(sl, Size)), "\n");
for i in [1..Length(pe)] do Print(Order(pe[i]), " ", Size(sl[i]), " ", spec(sl[i]), "\n"); od;
slq := List(qe, q -> Filtered(pe, p -> p*q in S));;
Print("slice sizes over C3^4: ", Collected(List(slq, Size)), "\n");
Print("distinct P-slices of Q-elements: ", Length(Set(slq)), "\n");
Print("distinct Q-slices: ", Length(Set(sl)), "\n");
QUIT;
