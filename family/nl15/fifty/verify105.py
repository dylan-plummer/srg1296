"""Independent verification of the 105 graphs of srg1296_three_rows.zip and comparison with the repository graphs."""
import itertools, glob, json, hashlib, os, sys, numpy as np, networkx as nx, igraph as ig
REPO = "/mnt/jinstore/JinLab02/dmp131/srg/brouwer/srg1296"
PAR = {518: (202, 210), 555: (234, 240), 592: (268, 272)}
I = np.eye(1296); J = np.ones((1296, 1296))
def adj_g6(fn):
    g = nx.read_graph6(fn); A = np.zeros((1296, 1296))
    for u, v in g.edges(): A[u, v] = A[v, u] = 1
    return A
def check(A):
    k = int(A.sum(1)[0])
    if not (A.sum(1) == k).all() or k not in PAR: return None
    l, m = PAR[k]
    return k if (A @ A == k * I + l * A + m * (J - I - A)).all() else None
def canon(A):
    g = ig.Graph.Adjacency(A.astype(np.int8).tolist(), mode="undirected")
    c = g.permute_vertices(g.canonical_permutation(sh="fl"))
    gens = g.automorphism_group(sh="fl")
    # orbits of the automorphism group
    parent = list(range(1296))
    def f(x):
        while parent[x] != x: parent[x] = parent[parent[x]]; x = parent[x]
        return x
    for p in gens:
        for x, y in enumerate(p):
            a, b = f(x), f(y)
            if a != b: parent[a] = b
    norb = len({f(x) for x in range(1296)})
    return hashlib.sha256(str(sorted(c.get_edgelist())).encode()).hexdigest(), int(g.count_automorphisms(sh="fl")), norb
out = {}
files = sorted(glob.glob("degree555/class_*_555.g6")) + sorted(glob.glob("aligned_hybrids/*.g6")) + sorted(glob.glob("minimal518/*.g6"))
for fn in files:
    A = adj_g6(fn); k = check(A)
    h, aut, norb = canon(A) if k else (None, None, None)
    out[fn] = dict(k=k, canon=h, aut=aut, orbits=norb)
    print(fn, k, aut, norb, flush=True)
# repository graphs
repo = {}
for k, lm in PAR.items():
    for fn in sorted(glob.glob(f"{REPO}/graphs/srg1296_{k}_{lm[0]}_{lm[1]}_class*.g6")):
        A = adj_g6(fn); h, aut, norb = canon(A); repo[fn] = h
json.dump({"new": out, "repo": repo}, open("verify105.json", "w"), indent=1)
bad = [f for f, r in out.items() if r["k"] is None]
print("not srg:", bad)
allh = [r["canon"] for r in out.values()]
print("distinct among 105:", len(set(allh)))
rh = set(repo.values())
new_classes = [f for f, r in out.items() if r["canon"] not in rh]
print("classes not in repository:", len(new_classes))
import collections
print("by degree (new classes):", collections.Counter(out[f]["k"] for f in new_classes))
print("vertex-transitive among new:", collections.Counter((out[f]["k"], out[f]["orbits"] == 1) for f in new_classes))
print("aut orders of non-VT:", collections.Counter((out[f]["k"], out[f]["aut"]) for f in new_classes if out[f]["orbits"] != 1))
