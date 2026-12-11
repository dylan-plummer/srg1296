G := SmallGroup(1296,3609);; e := Elements(G);;
P := SylowSubgroup(G,2);; Q := SylowSubgroup(G,3);;
gp := MinimalGeneratingSet(P);; gq := MinimalGeneratingSet(Q);;
cp := List(Tuples([0,1],4), t -> [Product([1..4], i -> gp[i]^t[i]), t]);;
cq := List(Tuples([0,1,2],4), t -> [Product([1..4], i -> gq[i]^t[i]), t]);;
out := OutputTextFile("coords.txt", false);; SetPrintFormattingStatus(out,false);
for g in e do
  a := First(cp, x -> x[1] = g^9);;  # 2-part: g^9 has order | 2 ... ensure projection
  od;
# projection: g = g2*g3 with g2 = g^(9*k) etc. Use g^? : 2-part = g^(81*u) where 81u = 1 mod 16 ; 3-part = g^(16w) where 16w=1 mod 81
u := (1/81) mod 16;; w := (1/16) mod 81;;
for g in e do
  a := First(cp, x -> x[1] = g^(81*u));; b := First(cq, x -> x[1] = g^(16*w));;
  AppendTo(out, JoinStringsWithSeparator(List(Concatenation(a[2], b[2]), String), " "), "\n");
od;
CloseStream(out); QUIT;
