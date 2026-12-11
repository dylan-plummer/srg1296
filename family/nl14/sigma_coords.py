"""Move the NL14(36) connection set D into the sigma-coordinates of srg1296 Construction VII (sigma = (M2, M3)).
Input: coords.txt (GAP exponent coordinates of Elements(SmallGroup(1296,3609))), D.txt, stab_mats.txt (GAP row-vector
matrices of an order-3 element s and an order-4 element t of Stab_Aut(G)(D)). Output: printed data + json."""
import itertools, json, numpy as np
C = np.loadtxt("coords.txt", dtype=int); D = [int(x) for x in open("D.txt").read().split()]
Dv = [(tuple(C[d][:4]), tuple(C[d][4:])) for d in D]
rows = [list(map(int, l.split())) for l in open("stab_mats.txt")]
S2, S3, T2, T3 = [np.array(r).reshape(4, 4) for r in rows]
# paper's maps as row-vector matrices: b -> b @ A
A2 = np.array([[0,1,0,0],[1,1,0,0],[0,0,0,1],[0,0,1,1]])   # (b1, b0+b1, b3, b2+b3)
A3 = np.array([[1,0,0,0],[0,1,0,0],[1,0,1,0],[0,1,0,1]])   # (v0+v2, v1+v3, v2, v3)
def inv(M, p):
    n = len(M); A = np.concatenate([M % p, np.eye(n, dtype=int)], 1)
    for c in range(n):
        r = next((r for r in range(c, n) if A[r, c] % p), None)
        if r is None: return None
        A[[c, r]] = A[[r, c]]; A[c] = A[c] * pow(int(A[c, c]), -1, p) % p
        for r in range(n):
            if r != c: A[r] = (A[r] - A[r, c] * A[c]) % p
    return A[:, n:]
def nullspace(M, p):
    M = M.copy() % p; r, piv = 0, []
    rows, cols = M.shape
    for c in range(cols):
        k = next((i for i in range(r, rows) if M[i, c]), None)
        if k is None: continue
        M[[r, k]] = M[[k, r]]; M[r] = M[r] * pow(int(M[r, c]), -1, p) % p
        for i in range(rows):
            if i != r: M[i] = (M[i] - M[i, c] * M[r]) % p
        piv.append(c); r += 1
    basis = []
    for f in [c for c in range(cols) if c not in piv]:
        v = np.zeros(cols, dtype=int); v[f] = 1
        for i, c in enumerate(piv): v[c] = (-M[i, f]) % p
        basis.append(v)
    return basis
def solutions(S, A, p):   # all invertible F with S F = F A (mod p)
    L = []
    for e in range(16):
        E = np.zeros(16, dtype=int); E[e] = 1; E = E.reshape(4, 4)
        L.append(((S @ E - E @ A) % p).flatten())
    basis = nullspace(np.array(L).T, p); out = []
    for c in itertools.product(range(p), repeat=len(basis)):
        F = (sum(ci * b for ci, b in zip(c, basis)) % p).reshape(4, 4)
        Fi = inv(F, p)
        if Fi is not None: out.append((F, Fi))
    return out
def best(S, A, T, p):
    sols = solutions(S, A, p)
    score = lambda FF: (int(np.count_nonzero((FF[1] @ T @ FF[0]) % p)), tuple(((FF[1] @ T @ FF[0]) % p).flatten()))
    sols.sort(key=score)
    print(f"p={p}: {len(sols)} conjugators; best tau part (row matrix):\n{(sols[0][1] @ T @ sols[0][0]) % p}")
    return sols[0]
F2, F2i = best(S2, A2, T2, 2)
F3, F3i = best(S3, A3, T3, 3)
tau2 = (F2i @ T2 @ F2) % 2; tau3 = (F3i @ T3 @ F3) % 3
DD = {(tuple(int(x) for x in np.array(a) @ F2 % 2), tuple(int(x) for x in np.array(b) @ F3 % 3)) for a, b in Dv}
assert len(DD) == 518
# sigma- and tau-invariance in new coordinates
ap = lambda M, p, v: tuple(int(x) for x in np.array(v) @ M % p)
assert {(ap(A2, 2, a), ap(A3, 3, b)) for a, b in DD} == DD and {(ap(tau2, 2, a), ap(tau3, 3, b)) for a, b in DD} == DD
Z4 = (0, 0, 0, 0); s = lambda v: "".join(map(str, v))
def proj(T):   # normalized projective points: first nonzero coordinate 1
    return sorted(s(v) for v in T if any(v) and v[next(i for i in range(4) if v[i])] == 1)
ring = lambda a: {b for (x, b) in DD if x == a}
T0 = ring(Z4); P0 = proj(T0)
orbits, seen = [], set()
for a in sorted(itertools.product(range(2), repeat=4), key=s):
    if not any(a) or a in seen: continue
    o = [a, ap(A2, 2, a), ap(A2, 2, ap(A2, 2, a))]; seen |= set(o); orbits.append(a)
seeds = [(s(a), Z4 in ring(a), proj(ring(a))) for a in orbits]
seeds.sort(key=lambda t: (t[1], t[0]))
print("T0: |P0| =", len(P0), " ".join(P0))
for lab, z, P in seeds: print(lab, "yes" if z else "no", len(P), " ".join(P))
json.dump({"P0": P0, "seeds": seeds, "tau2_row": tau2.tolist(), "tau3_row": tau3.tolist(),
           "F2": F2.tolist(), "F3": F3.tolist(), "D": sorted([s(a) + s(b) for a, b in DD])}, open("nl14_sigma.json", "w"), indent=1)
