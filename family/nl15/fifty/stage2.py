"""Degree-555 Cayley classes 1-50: field connection sets from lexicographic lists, dual pairs (trace pairing),
and the 600 GAP-indexed PDSs (difference counts + isomorphism with the class graph)."""
import itertools, json, hashlib, cmath, csv, collections, numpy as np, igraph as ig
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
A16 = powers(2, [1, 0, 0, 1, 1], 4); B81 = powers(3, [2, 0, 0, 1, 1], 4); Z = (0,) * 4
la = {v: i for i, v in enumerate(A16)}; lb = {v: j for j, v in enumerate(B81)}
B2 = list(itertools.product(range(2), repeat=4)); T3 = list(itertools.product(range(3), repeat=4))
V = [(b, t) for b in B2 for t in T3]; idx = {x: i for i, x in enumerate(V)}
TRA, TRB = [], []
for i in range(15):
    s = [0] * 4
    for t in range(4): s = [(x + y) % 2 for x, y in zip(s, A16[(i * 2 ** t) % 15])]
    TRA.append(s[0])
for j in range(80):
    s = [0] * 4
    for t in range(4): s = [(x + y) % 3 for x, y in zip(s, B81[(j * 3 ** t) % 80])]
    TRB.append(s[0])
w3 = cmath.exp(2j * cmath.pi / 3)
I = np.eye(1296); J = np.ones((1296, 1296))
def cay(D):
    A = np.zeros((1296, 1296))
    for i, (b, t) in enumerate(V):
        for (x, y) in D: A[i, idx[(tuple((p + q) % 2 for p, q in zip(b, x)), tuple((p + q) % 3 for p, q in zip(t, y)))]] = 1
    return A
def canon(A):
    g = ig.Graph.Adjacency(A.astype(np.int8).tolist(), mode="undirected")
    c = g.permute_vertices(g.canonical_permutation(sh="fl")); return hashlib.sha256(str(sorted(c.get_edgelist())).encode()).hexdigest()
ver = json.load(open("verify105.json"))["new"]
canon_cls = {c: ver[f"degree555/class_{c:03d}_555.g6"]["canon"] for c in range(1, 51)}
logs = {}
for c in range(1, 51):
    D = [V[i] for i in map(int, open(f"degree555/class_{c:03d}.txt").read().split())]
    A = cay(D); ok = (A @ A == 555 * I + 234 * A + 240 * (J - I - A)).all() and canon(A) == canon_cls[c]
    Dl = {(-1 if not any(b) else la[b], -1 if not any(t) else lb[t]) for b, t in D}
    logs[c] = Dl
    chi = lambda cc, e: sum((-1) ** (0 if (cc < 0 or i < 0) else TRA[(cc + i) % 15]) * w3 ** (0 if (e < 0 or j < 0) else TRB[(e + j) % 80]) for i, j in Dl).real
    Ds = [(cc, e) for cc in range(-1, 15) for e in range(-1, 80) if (cc, e) != (-1, -1) and round(chi(cc, e)) == -21]
    Dsv = [(Z if i < 0 else A16[i], Z if j < 0 else B81[j]) for i, j in Ds]
    hd = canon(cay(Dsv)); partner = [d for d, h in canon_cls.items() if h == hd]
    print(c, "srg+g6", bool(ok), "dual ->", partner, flush=True)
    with open(f"connset_{c}.txt", "w") as f:
        f.write("1296 555 234 240\n")
        for i, j in sorted(Dl): f.write(f"{'-' if i < 0 else i} {'-' if j < 0 else j}\n")
T = {gid: np.loadtxt(f"../nl80/mult_{gid}.txt", dtype=np.int32) for gid in (3609, 3608, 1881, 3050)}
stats = collections.Counter(); bad = []
for r in csv.DictReader(open("degree555/pds.csv")):
    gid = int(r["gid"]); t = T[gid]; e = int(t[0, 0])
    D = np.zeros(1296, dtype=bool); D[[int(x) for x in r["pds_set"].split()]] = True
    A = D[t].astype(np.float64)
    ok = D.sum() == 555 and not D[e] and (A == A.T).all() and (A @ A == 555 * I + 234 * A + 240 * (J - I - A)).all()
    iso = canon(A) == canon_cls[int(r["graph_class"].split("_")[1])]
    stats[(gid, bool(ok), iso)] += 1
    if not (ok and iso): bad.append((gid, r["graph_class"]))
print("PDS:", dict(stats), "bad:", bad[:10])
