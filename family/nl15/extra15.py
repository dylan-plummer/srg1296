import itertools, csv, hashlib, numpy as np, igraph as ig, networkx as nx
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
A16 = powers(2, [1, 0, 0, 1, 1], 4)
TRA = []
for i in range(15):
    s = [0] * 4
    for t in range(4): s = [(x + y) % 2 for x, y in zip(s, A16[(i * 2 ** t) % 15])]
    TRA.append(s[0])
pts = [b for b in itertools.product(range(2), repeat=4) if any(b)]
add = lambda x, y: tuple((a + b) % 2 for a, b in zip(x, y))
def canon_g6(fn):
    g = ig.Graph(n=1296, edges=list(nx.read_graph6(fn).edges()))
    c = g.permute_vertices(g.canonical_permutation(sh="fl")); return hashlib.sha256(str(sorted(c.get_edgelist())).encode()).hexdigest(), g
for cls in (1, 2):
    L = [l.split() for l in open(f"../../connsets/srg1296_555_234_240_class{cls}.txt") if l.strip() and not l.startswith("#")][1:]
    D = {(-1 if i == "-" else int(i), -1 if j == "-" else int(j)) for i, j in L}
    U0 = {A16[i] for i, j in D if j < 0 and i >= 0}
    vals = {c: sum((-1) ** (0 if i < 0 else TRA[(c + i) % 15]) for i, j in D) for c in range(15)}
    S1 = {A16[c] for c, v in vals.items() if v == 15}
    plane = lambda S: len(S) == 3 and all(add(x, y) in S for x in S for y in S if x != y)
    comp_plane = lambda S: plane(set(pts) - set(S))
    print(f"class{cls}: values {sorted(set(vals.values()))}; |U0| = {len(U0)} plane-minus-0: {plane(U0)}; |S1| = {len(S1)} complement of a plane: {comp_plane(S1)}")
# GAP-index PDS check with exported table of SmallGroup(1296,3609)
t = np.loadtxt("mult_3609.txt"  # written by ../nl14/census/tables.g
                , dtype=np.int32); e = int(t[0, 0])
I = np.eye(1296, dtype=np.int64); J = np.ones((1296, 1296), dtype=np.int64)
cn = {cls: canon_g6(f"../../graphs/srg1296_555_234_240_class{cls}.g6") for cls in (1, 2)}
for r in csv.DictReader(open("abelian_pds.csv")):
    D = np.zeros(1296, dtype=bool); D[[int(x) for x in r["pds_set"].split()]] = True
    A = D[t].astype(np.int64)
    ok = D.sum() == 555 and not D[e] and (A == A.T).all() and (A @ A == 555 * I + 234 * A + 240 * (J - I - A)).all()
    g = ig.Graph.Adjacency(A.tolist(), mode="undirected"); c = g.permute_vertices(g.canonical_permutation(sh="fl"))
    h = hashlib.sha256(str(sorted(c.get_edgelist())).encode()).hexdigest()
    print("GAP-index PDS for class", r["graph_class"], "srg:", bool(ok), " iso to class graph:", h == cn[int(r["graph_class"])][0])
for cls in (1, 2):
    g = cn[cls][1]; N0 = set(g.neighbors(0)); best = 0
    for x in sorted(N0):
        best = max(best, g.induced_subgraph(sorted(N0 & set(g.neighbors(x)))).clique_number())
    print(f"class{cls} omega = {best + 2}")
