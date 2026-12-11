#!/usr/bin/env python3
"""Checks for graph IX in field coordinates (plain Python 3): Table 6 of the paper parsed from srg1296.tex equals
nl14_sigma.json; U0 and S1 (trace pairing, as in the paper); ring types L_i of both IX.1 and IX.2; zero ring T0."""
import itertools, cmath, collections, json, re
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
A16 = powers(2, [1, 0, 0, 1, 1], 4); B81 = powers(3, [2, 0, 0, 1, 1], 4); Z = (0,) * 4
tex = open("../../paper/srg1296.tex").read()
tab = tex[tex.index("\\label{tab:IX}"):]; tab = tab[:tab.index("\\end{tabular}")]
body = tab[tab.index("\\midrule") + 8:tab.index("\\bottomrule")]
P0, seeds, cur = [], [], None
for r in [r.strip() for r in body.split("\\\\") if r.strip()]:
    cells = [c.strip() for c in r.split("&")]; pts = re.findall(r"\b[012]{4}\b", cells[2])
    if cells[0] == "---": cur = "P0"; P0 += pts
    elif cells[0] == "": (P0 if cur == "P0" else seeds[-1][2]).extend(pts)
    else: cur = "s"; seeds.append((cells[0], cells[1] == "yes", pts))
J = json.load(open("nl14_sigma.json"))
print("Table 6 as printed equals nl14_sigma.json:", sorted(P0) == J["P0"] and
      [(l, z, sorted(p)) for l, z, p in seeds] == [(l, z, sorted(p)) for l, z, p in J["seeds"]])
TRA = []
for i in range(15):
    s = [0] * 4
    for t in range(4): s = [(x + y) % 2 for x, y in zip(s, A16[(i * 2 ** t) % 15])]
    TRA.append(s[0])
M2 = lambda b: (b[1], (b[0] + b[1]) % 2, b[3], (b[2] + b[3]) % 2)
pts = [b for b in itertools.product(range(2), repeat=4) if any(b)]
orb = {b: frozenset([b, M2(b), M2(M2(b))]) for b in pts}
Q = set()
for c in itertools.product(range(2), repeat=10):
    q = lambda x: (c[0]*x[0] + c[1]*x[1] + c[2]*x[2] + c[3]*x[3] + c[4]*x[0]*x[1] + c[5]*x[0]*x[2] + c[6]*x[0]*x[3]
                   + c[7]*x[1]*x[2] + c[8]*x[1]*x[3] + c[9]*x[2]*x[3]) % 2
    Q.add(frozenset(x for x in pts if q(x) == 0))
grid = lambda S: len(S) == 9 and frozenset(S) in Q          # 9 zeros of a quadratic form = hyperbolic quadric
w = cmath.exp(2j * cmath.pi / 3)
reps = [d for d in itertools.product(range(3), repeat=4) if any(d) and d[next(i for i in range(4) if d[i])] == 1]
for cls in (1, 2):
    L = [l.split() for l in open(f"../../connsets/srg1296_518_202_210_class{cls}.txt") if l.strip() and not l.startswith("#")][1:]
    D = {(-1 if i == "-" else int(i), -1 if j == "-" else int(j)) for i, j in L}
    U0 = {A16[i] for i, j in D if j < 0 and i >= 0}
    S1 = {A16[c] for c in range(15) if sum((-1) ** (0 if i < 0 else TRA[(c + i) % 15]) for i, j in D) == 14}
    print(f"IX.{cls}: |U0| = {len(U0)}, complement of U0 is a grid: {grid(set(pts) - U0)}, U0 union of sigma-orbits: "
          f"{all(orb[b] <= U0 for b in U0)};  |S1| = {len(S1)}, S1 is a grid: {grid(S1)}")
    rings = collections.defaultdict(set)
    for i, j in D: rings[i].add(Z if j < 0 else B81[j])
    types = collections.Counter()
    for a, T in rings.items():
        if a < 0: continue
        cs = [round(sum(w ** (sum(x * y for x, y in zip(t, d)) % 3) for t in T).real) // 9 for d in reps]
        types[(len(T), Z in T, tuple(sorted(collections.Counter(c for c in cs if c).items())))] += 1
    print(f"   ring types (size, 0 in T, nonzero c_d with multiplicities): {dict(types)}")
    T0 = rings[-1]
    vals = collections.Counter(round(sum(w ** (sum(x * y for x, y in zip(t, d)) % 3) for t in T0).real)
                               for d in itertools.product(range(3), repeat=4) if any(d))
    subs = set()
    for x in T0:
        for y in T0:
            H = frozenset(tuple((i * p + j * q) % 3 for p, q in zip(x, y)) for i in range(3) for j in range(3))
            if len(H) == 9 and H - {Z} <= T0: subs.add(H)
    cov = [c for c in itertools.combinations(subs, 4) if set().union(*c) - {Z} == T0]
    print(f"   |T0| = {len(T0)}, character sums {dict(vals)}; partitions of T0 into four planes: {len(cov)}")
