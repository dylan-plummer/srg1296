import itertools, cmath, collections
def powers(p, poly, n):
    cur = [1] + [0] * (n - 1); out = []
    for _ in range(p ** n - 1):
        out.append(tuple(cur)); top = cur[-1]; cur = [0] + cur[:-1]
        cur = [(c - top * poly[i]) % p for i, c in enumerate(cur)]
    return out
B81 = powers(3, [2, 0, 0, 1, 1], 4); Z = (0,) * 4; w = cmath.exp(2j * cmath.pi / 3)
reps = [d for d in itertools.product(range(3), repeat=4) if any(d) and d[next(i for i in range(4) if d[i])] == 1]
allt = collections.Counter()
for c in range(1, 51):
    L = [l.split() for l in open(f"connset_{c}.txt") if l.strip() and not l.startswith("#")][1:]
    rings = collections.defaultdict(set)
    for i, j in L: rings[i].add(Z if j == "-" else B81[int(j)])
    for a, T in rings.items():
        if a == "-": continue
        cs = [round(sum(w ** (sum(x * y for x, y in zip(t, d)) % 3) for t in T).real) // 9 for d in reps]
        allt[(len(T), Z in T, tuple(sorted(collections.Counter(x for x in cs if x).items())))] += 1
print(dict(allt))
