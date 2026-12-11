import json, itertools, numpy as np, igraph as ig, collections
J = json.load(open("nl14_sigma.json"))
vec = lambda w: tuple(int(ch) for ch in w)
pm = lambda P: {vec(w) for w in P} | {tuple((-x) % 3 for x in vec(w)) for w in P}
M2 = lambda b: (b[1], (b[0] + b[1]) % 2, b[3], (b[2] + b[3]) % 2)
M3 = lambda v: ((v[0] + v[2]) % 3, (v[1] + v[3]) % 3, v[2], v[3])
Z = (0, 0, 0, 0)
D = {(Z, t) for t in pm(J["P0"])}
for lab, z, P in J["seeds"]:
    b, T = vec(lab), pm(P) | ({Z} if z else set())
    for _ in range(3):
        D |= {(b, t) for t in T}; b = M2(b); T = {M3(t) for t in T}
assert D == {(vec(w[:4]), vec(w[4:])) for w in J["D"]}, "printed data does not rebuild D"
F2 = list(itertools.product(range(2), repeat=4)); F3 = list(itertools.product(range(3), repeat=4))
V = [(a, b) for a in F2 for b in F3]; idx = {v: i for i, v in enumerate(V)}
def cay(D):
    A = np.zeros((1296, 1296), dtype=np.int64)
    for i, (a, b) in enumerate(V):
        for (x, y) in D:
            A[i, idx[(tuple((p + q) % 2 for p, q in zip(a, x)), tuple((p + q) % 3 for p, q in zip(b, y)))]] = 1
    return A
A = cay(D); I = np.eye(1296, dtype=np.int64); Jm = np.ones_like(A)
print("rebuilt from printed data; srg identity:", (A @ A == 518 * I + 202 * A + 210 * (Jm - I - A)).all())
# characters chi_{c,d}(a,b) = (-1)^{c.a} w^{d.b}
w = np.exp(2j * np.pi / 3)
Da = np.array([a for a, b in D]); Db = np.array([b for a, b in D])
chi = {}
for c in F2:
    for d in F3:
        chi[(c, d)] = round(float(np.real(np.sum((-1.0) ** (Da @ np.array(c)) * w ** (Db @ np.array(d))))))
vals = collections.Counter(v for k, v in chi.items() if k != (Z, Z)); print("character values:", vals)
Dstar = {k for k, v in chi.items() if k != (Z, Z) and v == -22}
print("|D*| =", len(Dstar))
As = cay(Dstar); print("D* srg:", (As @ As == 518 * I + 202 * As + 210 * (Jm - I - As)).all())
g = ig.Graph.Adjacency(A.tolist(), mode="undirected"); gs = ig.Graph.Adjacency(As.tolist(), mode="undirected")
print("|Aut| =", g.count_automorphisms(sh="fl"), " |Aut(dual)| =", gs.count_automorphisms(sh="fl"))
cg = g.permute_vertices(g.canonical_permutation(sh="fl")); cgs = gs.permute_vertices(gs.canonical_permutation(sh="fl"))
print("Cay(D) iso Cay(D*):", cg.get_edgelist() == cgs.get_edgelist())
# U0, S1, ring types
U0 = sorted(a for (a, b) in D if b == Z and any(a)); print("U0:", ["".join(map(str, a)) for a in U0])
S1 = [c for c in F2 if any(c) and chi[(c, Z)] == 14]; print("|S1| =", len(S1), ["".join(map(str, c)) for c in S1])
# hyperbolic quadric check: is the complement of U0 (9 pts) the zero set of a nondegenerate hyperbolic form?
pts = [a for a in F2 if any(a)]
def qforms():
    for coef in itertools.product(range(2), repeat=10):
        q = lambda x, c=coef: (c[0]*x[0] + c[1]*x[1] + c[2]*x[2] + c[3]*x[3] + c[4]*x[0]*x[1] + c[5]*x[0]*x[2] + c[6]*x[0]*x[3] + c[7]*x[1]*x[2] + c[8]*x[1]*x[3] + c[9]*x[2]*x[3]) % 2
        yield coef, q
def grid(S):
    return [coef for coef, q in qforms() if {x for x in pts if q(x) == 0} == set(S)]
print("complement of U0 is a zero set of a quadratic form:", bool(grid([p for p in pts if p not in U0])))
print("U0 is a zero set:", bool(grid(U0)), "; S1 complement zero set:", bool(grid([p for p in pts if p not in S1])), "; S1 zero set:", bool(grid(S1)))
def ctype(T):
    reps = [d for d in F3 if any(d) and d[next(i for i in range(4) if d[i])] == 1]
    cs = [round(float(np.real(sum(w ** (np.dot(t, d) % 3) for t in T)))) // 9 for d in reps]
    return (len(T), Z in T, tuple(sorted(collections.Counter(c for c in cs if c).items())))
print("ring types:", collections.Counter(ctype({b for (x, b) in D if x == a}) for a in pts))
T0 = {b for (x, b) in D if x == Z}
print("zero ring char values:", collections.Counter(round(float(np.real(sum(w ** (np.dot(t, d) % 3) for t in T0)))) for d in F3 if any(d)))
# T0 as union of order-9 subgroups
subs = set()
for x in T0:
    for y in T0:
        H = frozenset(tuple((i * p + j * q) % 3 for p, q in zip(x, y)) for i in range(3) for j in range(3))
        if len(H) == 9 and H - {Z} <= T0: subs.add(H)
cov = [c for c in itertools.combinations(subs, 4) if set().union(*c) - {Z} == T0]
print("order-9 subgroups in T0:", len(subs), "; partitions of T0 into 4 of them:", len(cov))
# clique number: 2 + max over neighbor reps of omega(common nbhd)
nb0 = np.nonzero(A[0])[0]; best = 0
for x in nb0:
    common = np.nonzero(A[0] & A[x])[0]
    best = max(best, g.induced_subgraph(common.tolist()).clique_number())
print("clique number:", best + 2)
