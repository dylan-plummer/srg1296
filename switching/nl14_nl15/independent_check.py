"""Independent check of the 42 fibre-switch graphs: rebuild U A U, srg identity, bliss canonical forms vs all known 518/555/592 graphs."""
import sys, json, hashlib, zipfile, io
from pathlib import Path
import numpy as np, igraph as ig
from itertools import product
from multiprocessing import Pool
B = Path('/mnt/jinstore/JinLab02/dmp131/srg/brouwer')
Z = Path(sys.argv[1])          # extracted archive
sys.path.insert(0, str(B/'work'/'nl15_extensions_20261211'))
from bridge import donor       # repo connset -> 16x81 kernel (binary a.[8,4,2,1], ternary lexicographic)

def g6read(blob):
    n = 1296; assert blob[:4] == bytes((126, 63, 83, 79)), blob[:4]
    bits = np.unpackbits(np.frombuffer(blob[4:4+(n*(n-1)//2+5)//6], np.uint8) - 63)
    bits = bits.reshape(-1, 8)[:, 2:].ravel()[:n*(n-1)//2]
    A = np.zeros((n, n), np.uint8); iu = np.triu_indices(n, 1)
    # graph6 order: j from 1..n-1, i<j
    I, J = [], []
    for j in range(1, n): I.extend(range(j)); J.extend([j]*j)
    A[I, J] = bits; return A | A.T

T = np.array(list(product(range(3), repeat=4)))
DIFF = ((T[:, None, :]-T[None, :, :]) % 3) @ [27, 9, 3, 1]
BA = np.arange(1296)//81; TA = np.arange(1296) % 81
BI = BA[:, None] ^ BA[None, :]; TI = DIFF[np.ix_(TA, TA)]
H = np.array([[(-1)**bin(a & b).count('1') for b in range(16)] for a in range(16)], float)

def srg_ok(A, k, l, m):
    A = A.astype(np.int32); n = len(A)
    return (A == A.T).all() and not A.diagonal().any() and (A.sum(1) == k).all() and \
        np.array_equal(A@A, k*np.eye(n, dtype=np.int32) + l*A + m*(1-np.eye(n, dtype=np.int32)-A))

def canon(A):
    g = ig.Graph.Adjacency(A.tolist(), mode='undirected')
    p = g.canonical_permutation(); h = g.permute_vertices(p)
    return hashlib.sha256(np.array(h.get_adjacency().data, np.uint8).tobytes()).hexdigest()

def autinfo(A):
    import pynauty
    n = len(A); adj = {i: np.flatnonzero(A[i]).tolist() for i in range(n)}
    gens, grpsize1, grpsize2, orbits, norb = pynauty.autgrp(pynauty.Graph(n, adjacency_dict=adj))
    from collections import Counter
    return round(grpsize1*10**grpsize2), sorted(Counter(orbits).values())

def one(row):
    k, l, m = row['parameters'][1:]
    G = g6read((Z/(row['graph']+'.g6')).read_bytes())
    src = row['source']
    if k == 555:
        f = B/'work'/'open_construction_20261211b'/'degree555'/(src+'.txt')
        X = np.zeros(1296, np.uint8); X[np.loadtxt(f, int)] = 1; X = X.reshape(16, 81)
    else:
        X = donor(B/'srg1296'/'connsets'/(src+'.txt')).astype(np.uint8)
    A = X[BI, TI]
    if 'normal' in row:
        side = (T @ row['normal']) % 3 != 0
    else:
        sub = T[row['subgroup']]; ids = np.full(81, -1); c = 0
        for i in range(81):
            if ids[i] >= 0: continue
            ids[((sub+T[i]) % 3) @ [27, 9, 3, 1]] = c; c += 1
        side = ((row['mask'] >> ids) & 1).astype(bool)
    e = np.ones(16); e[row['negative']] = -1
    Q = H @ np.diag(e) @ H / 16
    U = np.eye(1296)
    for t in np.flatnonzero(side):
        idx = 81*np.arange(16)+t; U[np.ix_(idx, idx)] = Q
    A2 = U @ A @ U; R = np.rint(A2)
    assert np.abs(A2-R).max() < 1e-9 and np.isin(R, [0, 1]).all()
    R = R.astype(np.uint8)
    return dict(graph=row['graph'], k=k, rebuilt=bool(np.array_equal(R, G)), srg=bool(srg_ok(G, k, l, m)),
                changed=int((R != A).sum()//2), donor=canon(A), canon=canon(G), aut=autinfo(G))

def known(args):
    name, blob = args
    return name, canon(g6read(blob))

if __name__ == '__main__':
    rows = json.loads((Z/'manifest.json').read_text())
    with Pool(8) as P:
        res = P.map(one, rows)
        # known graphs
        items = []
        S = B/'srg1296'
        for k, l, m in [(518, 202, 210), (555, 234, 240), (592, 268, 272)]:
            for f in sorted((S/'graphs').glob(f'srg1296_{k}_{l}_{m}_class*.g6')):
                items.append((f'cay:{f.stem}', f.read_bytes()))
        for f in sorted((S/'hybrids').glob('*/*.g6')): items.append((f'hyb:{f.parent.name}/{f.stem}', f.read_bytes()))
        with zipfile.ZipFile(S/'switching'/'non_cayley_68.zip') as zf:
            for nm in zf.namelist():
                if nm.endswith('.g6') and nm.split('/')[0] in ('560', '592', '385', '420'):
                    if nm.split('/')[0] == '592': items.append((f'sw68:{nm}', zf.read(nm)))
        kn = P.map(known, items)
    json.dump(dict(res=res, known=kn), open(sys.argv[2], 'w'), indent=1)
    kc = {}
    for nm, c in kn: kc.setdefault(c, []).append(nm)
    print('known graphs', len(kn), 'distinct', len(kc))
    newc = {}
    for r in res:
        newc.setdefault(r['canon'], []).append(r['graph'])
        print(r['graph'], r['k'], 'rebuilt', r['rebuilt'], 'srg', r['srg'], 'changed', r['changed'], 'aut', r['aut'],
              'donor=', kc.get(r['donor']), 'clash', kc.get(r['canon']))
    print('new distinct', len(newc), 'of', len(res), '; any clash with known:', any(c in kc for c in newc))
