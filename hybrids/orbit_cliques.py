"""Exact max clique through one vertex per Aut-orbit (pynauty orbits; Cliquer via igraph), for the hybrids with differing claims."""
import sys, json
from pathlib import Path
import numpy as np, igraph as ig, pynauty
from multiprocessing import Pool
sys.path.insert(0, sys.argv[1]); from check import g6read
R = Path('/mnt/jinstore/JinLab02/dmp131/srg/brouwer/srg1296/hybrids')
def omega_through(A, v):
    N = np.flatnonzero(A[v]); best = 0
    for x in N:
        C = N[A[x, N].astype(bool)]
        if len(C) <= best: continue
        w = ig.Graph.Adjacency(A[np.ix_(C, C)].tolist(), mode='undirected').clique_number()
        best = max(best, w)
    return best + 2
def one(name):
    f = next(R.glob(f'*/{name}.g6')); A = g6read(f.read_bytes())
    g = pynauty.Graph(1296, adjacency_dict={i: np.flatnonzero(A[i]).tolist() for i in range(1296)})
    orb = pynauty.autgrp(g)[3]; reps = sorted(set(orb))
    return name, [(int(r), int((np.array(orb) == orb[r]).sum()), omega_through(A, r)) for r in reps]
if __name__ == '__main__':
    d = json.load(open('/mnt/jinstore/JinLab02/dmp131/srg/brouwer/work/open_construction_20261211b/hybrid_cliques.json'))
    names = [r['graph'] for r in d if len({o['omega'] for o in r['orbits']}) > 1]
    print('claimed differing', len(names), names, flush=True)
    with Pool(8) as P:
        for name, res in P.imap_unordered(one, names): print(name, res, flush=True)
