"""Independent check of the 80 NL14(36) connection sets (field coordinates, discrete-log format)."""
import networkx as nx, itertools, cmath, collections, json, sys, numpy as np, igraph as ig, hashlib
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
A16 = powers(2, [1, 0, 0, 1, 1], 4); B81 = powers(3, [2, 0, 0, 1, 1], 4); Z = (0,) * 4
F2 = list(itertools.product(range(2), repeat=4)); F3 = list(itertools.product(range(3), repeat=4))
V = [(a, b) for a in F2 for b in F3]; idx = {v: k for k, v in enumerate(V)}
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
def load(fn):
    L = [l.split() for l in open(fn) if l.strip() and not l.startswith("#")]
    assert tuple(map(int, L[0])) == (1296, 518, 202, 210)
    return {(-1 if i == "-" else int(i), -1 if j == "-" else int(j)) for i, j in L[1:]}
el = lambda i: Z if i < 0 else A16[i]; er = lambda j: Z if j < 0 else B81[j]
def adj(D):
    E = [(el(i), er(j)) for i, j in D]; A = np.zeros((1296, 1296), dtype=np.int64)
    for k, (a, b) in enumerate(V):
        for x, y in E: A[k, idx[(tuple((p + q) % 2 for p, q in zip(a, x)), tuple((p + q) % 3 for p, q in zip(b, y)))]] = 1
    return A
I = np.eye(1296, dtype=np.int64); J = np.ones((1296, 1296), dtype=np.int64)
def canon(A):
    g = ig.Graph.Adjacency(A.tolist(), mode="undirected")
    c = g.permute_vertices(g.canonical_permutation(sh="fl"))
    return hashlib.sha256(str(sorted(c.get_edgelist())).encode()).hexdigest(), g
def dual(D):
    return {(c, e) for c in range(-1, 15) for e in range(-1, 80) if (c, e) != (-1, -1) and round(sum(
        (-1) ** (0 if (c < 0 or i < 0) else TRA[(c + i) % 15]) * w3 ** (0 if (e < 0 or j < 0) else TRB[(e + j) % 80])
        for i, j in D).real) == -22}
pts = [b for b in F2 if any(b)]
Q = set()
for c in itertools.product(range(2), repeat=10):
    q = lambda x: (c[0]*x[0] + c[1]*x[1] + c[2]*x[2] + c[3]*x[3] + c[4]*x[0]*x[1] + c[5]*x[0]*x[2] + c[6]*x[0]*x[3]
                   + c[7]*x[1]*x[2] + c[8]*x[1]*x[3] + c[9]*x[2]*x[3]) % 2
    Q.add(frozenset(x for x in pts if q(x) == 0))
reps = [d for d in F3 if any(d) and d[next(i for i in range(4) if d[i])] == 1]
w = cmath.exp(2j * cmath.pi / 3)
def mult(D, x, y): return {((i + x) % 15 if i >= 0 else -1, (j + y) % 80 if j >= 0 else -1) for i, j in D}
res = {}
src = sys.argv[1]
for cls in range(1, 81):
    D = load(f"{src}/srg1296_518_202_210_class{cls}.txt")
    assert len(D) == 518 and (-1, -1) not in D
    A = adj(D); ok = bool((A @ A == 518 * I + 202 * A + 210 * (J - I - A)).all())
    h, g = canon(A); aut = int(g.count_automorphisms(sh="fl"))
    # compare with supplied graph6
    gg = ig.Graph(n=1296, edges=list(nx.read_graph6(f"{src}/../graphs/srg1296_518_202_210_class{cls}.g6").edges()))
    cg = gg.permute_vertices(gg.canonical_permutation(sh="fl"))
    h6 = hashlib.sha256(str(sorted(cg.get_edgelist())).encode()).hexdigest()
    Ds = dual(D); hd, _ = canon(adj(Ds))
    U0 = {A16[i] for i, j in D if j < 0 and i >= 0}
    S1 = {A16[c] for c in range(15) if sum((-1) ** (0 if i < 0 else TRA[(c + i) % 15]) for i, j in D) == 14}
    rings = collections.defaultdict(set)
    for i, j in D: rings[i].add(er(j))
    types = collections.Counter()
    for a, T in rings.items():
        if a < 0: continue
        cs = [round(sum(w ** (sum(x * y for x, y in zip(t, d)) % 3) for t in T).real) // 9 for d in reps]
        types[str((len(T), Z in T, tuple(sorted(collections.Counter(c for c in cs if c).items()))))] += 1
    T0 = rings[-1]
    t0vals = collections.Counter(round(sum(w ** (sum(x * y for x, y in zip(t, d)) % 3) for t in T0).real) for d in F3 if any(d))
    subs = set()
    for x in T0:
        for y in T0:
            H = frozenset(tuple((i * p + j * q) % 3 for p, q in zip(x, y)) for i in range(3) for j in range(3))
            if len(H) == 9 and H - {Z} <= T0: subs.add(H)
    planes4 = sum(1 for c in itertools.combinations(subs, 4) if set().union(*c) - {Z} == T0)
    stab = sum(1 for x in range(15) for y in range(80) if mult(D, x, y) == D)
    res[cls] = dict(srg=ok, canon=h, g6_iso=(h == h6), aut=aut, dual_canon=hd, U0_cogrid=(len(U0) == 6 and frozenset(set(pts) - U0) in Q),
                    S1_grid=(len(S1) == 9 and frozenset(S1) in Q), ring_types=dict(types), T0_vals=dict(t0vals), T0_four_planes=planes4, stab_mult=stab)
    print(cls, ok, aut, h == h6, len(U0), len(S1), dict(types), dict(t0vals), planes4, stab, flush=True)
json.dump(res, open("check80.json", "w"), indent=1)
canons = [r["canon"] for r in res.values()]
print("distinct canonical forms:", len(set(canons)))
cidx = {r["canon"]: c for c, r in res.items()}
pairs = {c: cidx.get(r["dual_canon"]) for c, r in res.items()}
print("dual partner found for all:", all(v is not None for v in pairs.values()), " self-dual:", sum(1 for c, v in pairs.items() if c == v))
print("dual pairs:", pairs)
ours = {}
for k in (1, 2):
    h, _ = canon(adj(load(f"../../../connsets/srg1296_518_202_210_class{k}.txt")))
    ours[k] = cidx.get(h)
print("paper IX.1 / IX.2 correspond to supplied classes:", ours)
print("ring type union:", collections.Counter(t for r in res.values() for t in r["ring_types"]))
