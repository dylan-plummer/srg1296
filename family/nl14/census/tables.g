for gid in [3609, 3608, 3321, 3061] do
  G := SmallGroup(1296, gid);; e := Elements(G);;
  Print(gid, " ", StructureDescription(G), " abelian=", IsAbelian(G), "\n");
  f := OutputTextFile(Concatenation("mult_", String(gid), ".txt"), false);; SetPrintFormattingStatus(f, false);
  for x in e do
    AppendTo(f, JoinStringsWithSeparator(List(e, y -> String(Position(e, x * y^-1) - 1)), " "), "\n");
  od;
  CloseStream(f);
od;
QUIT;
