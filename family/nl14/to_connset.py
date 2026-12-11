import json, sys
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
A16 = powers(2, [1, 0, 0, 1, 1], 4); B81 = powers(3, [2, 0, 0, 1, 1], 4)
la = {v: i for i, v in enumerate(A16)}; lb = {v: j for j, v in enumerate(B81)}
J = json.load(open("nl14_sigma.json"))
out = ["1296 518 202 210",
       "# graph IX: NL14(36), found by the pds-hybrid search in SmallGroup(1296,3609) (model K = C3:C4 of order 12, 10 Dec 2026)",
       "# sigma-coordinates of Construction VII (coefficient vectors); invariant under sigma = (alpha^5-type M2, unipotent M3),",
       "# under tau: (b0,b1,b2,b3) -> (b3,b2,b1,b0), (v0,v1,v2,v3) -> (-v1,v0,v3,-v2), and under -1"]
rows = []
for w in J["D"]:
    a = tuple(int(c) for c in w[:4]); b = tuple(int(c) for c in w[4:])
    rows.append(("-" if not any(a) else str(la[a]), "-" if not any(b) else str(lb[b])))
rows.sort(key=lambda r: (-1 if r[0] == "-" else int(r[0]), -1 if r[1] == "-" else int(r[1])))
out += [f"{i} {j}" for i, j in rows]
open(sys.argv[1], "w").write("\n".join(out) + "\n")
print(len(rows), "elements written")
