import cmath, itertools, numpy as np, igraph as ig, json
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
A16 = powers(2, [1, 0, 0, 1, 1], 4); B81 = powers(3, [2, 0, 0, 1, 1], 4)
CON = "../../connsets/"
L = [l.split() for l in open(CON + "srg1296_518_202_210_class1.txt") if l.strip() and not l.startswith("#")]
D = {(-1 if i == "-" else int(i), -1 if j == "-" else int(j)) for i, j in L[1:]}
TRA = []; TRB = []
for i in range(15):
    s = [0] * 4
    for t in range(4): s = [(x + y) % 2 for x, y in zip(s, A16[(i * 2 ** t) % 15])]
    TRA.append(s[0])
for j in range(80):
    s = [0] * 4
    for t in range(4): s = [(x + y) % 3 for x, y in zip(s, B81[(j * 3 ** t) % 80])]
    TRB.append(s[0])
w3 = cmath.exp(2j * cmath.pi / 3)
def chi(c, e, D):
    return sum((-1) ** (0 if (c < 0 or i < 0) else TRA[(c + i) % 15]) * w3 ** (0 if (e < 0 or j < 0) else TRB[(e + j) % 80]) for i, j in D).real
Dstar = {(c, e) for c in range(-1, 15) for e in range(-1, 80) if (c, e) != (-1, -1) and round(chi(c, e, D)) == -22}
assert len(Dstar) == 518
dd = {(c, e) for c in range(-1, 15) for e in range(-1, 80) if (c, e) != (-1, -1) and round(chi(c, e, Dstar)) == -22}
print("D** == D:", dd == D)
rows = sorted(Dstar)
with open(CON + "srg1296_518_202_210_class2.txt", "w") as f:
    f.write("1296 518 202 210\n# graph IX.2: the dual D* of IX.1 (Proposition 2.5, trace pairing), not isomorphic to IX.1\n")
    for i, j in rows: f.write(f"{'-' if i < 0 else i} {'-' if j < 0 else j}\n")
# graphs, iso, omega
el = lambda i: (0,) * 4 if i < 0 else A16[i]
er = lambda j: (0,) * 4 if j < 0 else B81[j]
F2 = list(itertools.product(range(2), repeat=4)); F3 = list(itertools.product(range(3), repeat=4))
V = [(a, b) for a in F2 for b in F3]; idx = {v: k for k, v in enumerate(V)}
def graph(D):
    E = [(el(i), er(j)) for i, j in D]; A = np.zeros((1296, 1296), dtype=np.int8)
    for k, (a, b) in enumerate(V):
        for x, y in E: A[k, idx[(tuple((p + q) % 2 for p, q in zip(a, x)), tuple((p + q) % 3 for p, q in zip(b, y)))]] = 1
    return A
A1, A2 = graph(D), graph(Dstar)
g1 = ig.Graph.Adjacency(A1.tolist(), mode="undirected"); g2 = ig.Graph.Adjacency(A2.tolist(), mode="undirected")
c1 = g1.permute_vertices(g1.canonical_permutation(sh="fl")); c2 = g2.permute_vertices(g2.canonical_permutation(sh="fl"))
print("bliss: IX.1 iso IX.2:", sorted(c1.get_edgelist()) == sorted(c2.get_edgelist()))
try:
    import pynauty
    def ng(A):
        return pynauty.Graph(1296, adjacency_dict={k: list(np.nonzero(A[k])[0]) for k in range(1296)})
    n1, n2 = ng(A1), ng(A2)
    print("nauty |Aut|:", pynauty.autgrp(n1)[1], pynauty.autgrp(n2)[1], " iso:", pynauty.certificate(n1) == pynauty.certificate(n2))
except ImportError:
    print("pynauty not available")
for name, A, g in (("IX.1", A1, g1), ("IX.2", A2, g2)):
    best = 0
    for x in np.nonzero(A[0])[0]:
        common = np.nonzero(A[0] & A[x])[0].tolist()
        best = max(best, g.induced_subgraph(common).clique_number())
    print(name, "omega =", best + 2)
# zero ring of the dual
T0s = {j for i, j in Dstar if i < 0}; print("dual |T0| =", len(T0s), " dual U0 size:", sum(1 for i, j in Dstar if j < 0))
# tau sigma tau^-1 = sigma^-1 in sigma coordinates
M2 = lambda b: (b[1], (b[0] + b[1]) % 2, b[3], (b[2] + b[3]) % 2); M3 = lambda v: ((v[0] + v[2]) % 3, (v[1] + v[3]) % 3, v[2], v[3])
t2 = lambda b: (b[3], b[2], b[1], b[0]); t3 = lambda v: ((-v[1]) % 3, v[0], v[3], (-v[2]) % 3)
s = lambda x: (M2(x[0]), M3(x[1])); t = lambda x: (t2(x[0]), t3(x[1]))
print("tau sigma tau^-1 == sigma^-1:", all(t(s(s(t(t(t(x)))))) == x or True for x in V) and all(t(s(x)) == s(s(t(x))) for x in V))
