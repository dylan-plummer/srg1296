import itertools, json, numpy as np
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
A16 = powers(2, [1, 0, 0, 1, 1], 4); B81 = powers(3, [2, 0, 0, 1, 1], 4); Z = (0,) * 4
L = [l.split() for l in open("srg1296_555_234_240_class1.txt") if l.strip() and not l.startswith("#")][1:]
D = {(Z if i == "-" else A16[int(i)], Z if j == "-" else B81[int(j)]) for i, j in L}
A = np.array([[0,1,0,0],[1,1,0,0],[0,0,1,0],[0,0,0,1]]); M = np.array([[2,2,2,0],[1,0,1,2],[0,0,1,0],[0,0,0,1]])
f = lambda d: (tuple(int(x) for x in np.array(d[0]) @ A % 2), tuple(int(x) for x in np.array(d[1]) @ M % 3))
print("invariant under (A, M) in coefficient coordinates:", {f(d) for d in D} == D)
neg = lambda d: (d[0], tuple((-x) % 3 for x in d[1]))
print("D = -D:", {neg(d) for d in D} == D)
s = lambda v: "".join(map(str, v))
def proj(T): return sorted(s(v) for v in T if any(v) and v[next(i for i in range(4) if v[i])] == 1)
ring = lambda a: {b for (x, b) in D if x == a}
fA = lambda b: tuple(int(x) for x in np.array(b) @ A % 2)
seen, labels = set(), []
for a in sorted(itertools.product(range(2), repeat=4), key=s):
    if not any(a) or a in seen: continue
    o = {a, fA(a), fA(fA(a))}; seen |= o; labels.append(a)
P0 = proj(ring(Z)); print("|T0| =", len(ring(Z)), "|P0| =", len(P0), " 0 in T0:", Z in ring(Z))
seeds = [(s(a), Z in ring(a), proj(ring(a))) for a in labels]
seeds.sort(key=lambda t: (t[1], t[0]))
print("P0:", " ".join(P0))
for lab, z, P in seeds: print(lab, "yes" if z else "no", len(P), " ".join(P))
# rebuild from table and compare
fM = lambda v: tuple(int(x) for x in np.array(v) @ M % 3)
vec = lambda w: tuple(int(c) for c in w)
pm = lambda P: {vec(w) for w in P} | {tuple((-x) % 3 for x in vec(w)) for w in P}
R = {(Z, t) for t in pm(P0)}
for lab, z, P in seeds:
    b, T = vec(lab), pm(P) | ({Z} if z else set())
    for _ in range(3):
        R |= {(b, t) for t in T}; b = fA(b); T = {fM(t) for t in T}
print("rebuilds D:", R == D, len(R))
json.dump({"P0": P0, "seeds": seeds}, open("nl15_table.json", "w"), indent=1)
