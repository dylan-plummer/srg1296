C := List(SplitString(StringFile("coords.txt"),"\n"), l -> List(SplitString(l," "),Int));; C := Filtered(C, l->Length(l)=8);;
D := List(Filtered(SplitString(StringFile("D.txt")," \n"), s->s<>""), Int);;
pts := List(C, c -> [c{[1..4]}*Z(2)^0, c{[5..8]}*Z(3)^0]);;
Dp := Set(pts{D+1});;
DP := DirectProduct(GL(4,2),GL(4,3));; p1 := Projection(DP,1);; p2 := Projection(DP,2);;
actDP := function(p, g) return [p[1]*Image(p1,g), p[2]*Image(p2,g)]; end;;
hom := ActionHomomorphism(DP, pts, actDP);; P := Image(hom);;
St := Stabilizer(P, Set(List(Dp, x -> Position(pts, x))), OnSets);;
s := First(Elements(St), x -> Order(x)=3);; t := First(Elements(St), x -> Order(x)=4);;
Print("t s t^-1 = s^-1: ", t*s*t^-1 = s^-1, "  St = <s,t>: ", Size(Group(s,t))=12, "\n");
ms := PreImagesRepresentative(hom,s);; mt := PreImagesRepresentative(hom,t);;
f := OutputTextFile("stab_mats.txt", false);; SetPrintFormattingStatus(f,false);
for M in [Image(p1,ms), Image(p2,ms), Image(p1,mt), Image(p2,mt)] do
  AppendTo(f, JoinStringsWithSeparator(List(Flat(List(M, r -> List(r, IntFFE))), String), " "), "\n"); od;
CloseStream(f); QUIT;
