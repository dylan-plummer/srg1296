"""Local graphs (first subconstituents) of Cay(G,D) for dual pairs: cospectral? non-isomorphic (max common nbrs of adjacent pair)?"""
import sys, itertools, numpy as np
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
A16 = powers(2, [1, 0, 0, 1, 1], 4); B81 = powers(3, [2, 0, 0, 1, 1], 4); Z = (0,) * 4
def load(fn):
    L = [l.split() for l in open(fn) if l.strip() and not l.startswith("#")][1:]
    return [(Z if i == "-" else A16[int(i)], Z if j == "-" else B81[int(j)]) for i, j in L]
def local(D):
    S = set(D); n = len(D)
    sub = lambda x, y: (tuple((p - q) % 2 for p, q in zip(x[0], y[0])), tuple((p - q) % 3 for p, q in zip(x[1], y[1])))
    L = np.array([[1.0 if (i != j and sub(D[i], D[j]) in S) else 0.0 for j in range(n)] for i in range(n)])
    return L
pairs = [tuple(map(int, p.split(":"))) for p in sys.argv[2].split(",")]
for c1, c2 in pairs:
    L1 = local(load(sys.argv[1].format(c1))); L2 = local(load(sys.argv[1].format(c2)))
    e1 = np.sort(np.linalg.eigvalsh(L1)); e2 = np.sort(np.linalg.eigvalsh(L2))
    t1 = int(((L1 @ L1) * L1).max()); t2 = int(((L2 @ L2) * L2).max())
    print(f"{c1}:{c2} deg {int(L1.sum(1)[0])}/{int(L2.sum(1)[0])} cospectral {np.allclose(e1, e2, atol=1e-6)} maxdiff {np.abs(e1-e2).max():.2e}  local triangle max {t1} vs {t2}", flush=True)
