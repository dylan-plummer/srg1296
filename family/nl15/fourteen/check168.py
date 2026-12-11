"""Independent check of the 1,040 PDSs (GAP Elements order, 0-based) in SmallGroup(1296, gid): difference counts via an
exported x*y^-1 table, and isomorphism of Cay(G, D) with the claimed class graph (bliss canonical form vs check80.json)."""
import gzip, csv, json, hashlib, collections, numpy as np, igraph as ig
T = {gid: np.loadtxt(f"mult_{gid}.txt"  # from ../../nl14/census/tables.g (gids 3609, 3608, 1881, 3050)
                , dtype=np.int32) for gid in (3609, 3608, 1881, 3050)}
for gid, t in T.items():
    e = int(t[0, 0]); assert (np.diag(t) == e).all(), gid
canon80 = {int(c): r["canon"] for c, r in json.load(open("check14.json")).items()}  # check14 output
stats = collections.Counter(); bad = []
rows = list(csv.DictReader(open("pds.csv")))
I = np.eye(1296); J = np.ones((1296, 1296))   # float64 BLAS: exact for these integer sizes
for n, r in enumerate(rows):
    gid = int(r["gid"]); t = T[gid]; e = int(t[0, 0])
    D = np.zeros(1296, dtype=bool); D[[int(x) for x in r["pds_set"].split()]] = True
    inv = t[e]                      # inv[y] = e * y^-1
    ok = D.sum() == 555 and not D[e] and all(D[inv[np.nonzero(D)[0]]])
    A = D[t].astype(np.float64)     # A[x, y] = [x y^-1 in D]
    ok = ok and (A == A.T).all() and (A @ A == 555 * I + 234 * A + 240 * (J - I - A)).all()
    g = ig.Graph.Adjacency(A.astype(np.int8).tolist(), mode="undirected")
    c = g.permute_vertices(g.canonical_permutation(sh="fl"))
    h = hashlib.sha256(str(sorted(c.get_edgelist())).encode()).hexdigest()
    iso = h == canon80[int(r["graph_class"].split("_")[1])]
    stats[(gid, bool(ok), iso)] += 1
    if not (ok and iso): bad.append((n, gid, r["graph_class"], bool(ok), iso))
    if n % 50 == 0: print(n, dict(stats), flush=True)
print("FINAL", dict(stats), "bad:", bad[:20])
per = collections.defaultdict(collections.Counter)
for r in rows: per[int(r["graph_class"].split("_")[1])][int(r["gid"])] += 1
print("PDS counts per graph (gid -> count), distinct patterns:", collections.Counter(tuple(sorted(v.items())) for v in per.values()))
