import sys, networkx as nx, igraph as ig, numpy as np, time
for cls in map(int, sys.argv[1:]):
    t = time.time()
    g = ig.Graph(n=1296, edges=list(nx.read_graph6(f"../../../graphs/srg1296_518_202_210_class{cls}.g6").edges()))
    N0 = set(g.neighbors(0)); best = 0
    for x in sorted(N0):
        common = sorted(N0 & set(g.neighbors(x)))
        best = max(best, g.induced_subgraph(common).clique_number())
    print(cls, best + 2, round(time.time() - t, 1), flush=True)
