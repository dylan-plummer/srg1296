import sys, hashlib, numpy as np, igraph as ig
sys.argv = [sys.argv[0]] + sys.argv[1:]
exec(open("local_cospec.py").read().split("pairs = ")[0])
def canon(L):
    g = ig.Graph.Adjacency(L.astype(int).tolist(), mode="undirected")
    c = g.permute_vertices(g.canonical_permutation(sh="fl"))
    return hashlib.sha256(str(sorted(c.get_edgelist())).encode()).hexdigest(), g.count_automorphisms(sh="fl")
pat = sys.argv[1]; pairs = [tuple(map(int, p.split(":"))) for p in sys.argv[2].split(",")]
same = 0
for c1, c2 in pairs:
    (h1, a1), (h2, a2) = canon(local(load(pat.format(c1)))), canon(local(load(pat.format(c2))))
    same += h1 == h2
    print(c1, c2, "isomorphic" if h1 == h2 else "non-isomorphic", "|Aut| local:", a1, a2, flush=True)
print("pairs with isomorphic local graphs:", same, "of", len(pairs))
