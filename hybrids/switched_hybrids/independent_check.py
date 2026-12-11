"""Independent check of the ten mixed graphs: rebuild U A U from the repo hybrids, srg identity, bliss canon vs everything."""
import sys, json
from pathlib import Path
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import g6read, srg_ok, canon, autinfo, T, H, B
Z = Path(sys.argv[1])
HY = B/'srg1296'/'hybrids'
def one(row):
    k = row['degree']; l, m = {518: (202, 210), 555: (234, 240)}[k]
    G = g6read((Z/(row['name']+'.g6')).read_bytes())
    src = next(HY.glob(f"*/{row['donor']}.g6"))
    A = g6read(src.read_bytes())
    cut = (T @ row['axis']) % 3 == 0
    e = np.ones(16); e[row['negative']] = -1
    Q = H @ np.diag(e) @ H / 16; U = np.eye(1296)
    for t in np.flatnonzero(cut):
        idx = 81*np.arange(16)+t; U[np.ix_(idx, idx)] = Q
    A2 = U @ A @ U; R = np.rint(A2)
    ok01 = np.abs(A2-R).max() < 1e-9 and np.isin(R, [0, 1]).all()
    return dict(graph=row['name'], k=k, donor=row['donor'], rebuilt=bool(ok01 and np.array_equal(R.astype(np.uint8), G)),
                srg=bool(srg_ok(G, k, l, m)), donor_srg=bool(srg_ok(A, k, l, m)), canon=canon(G), aut=autinfo(G))
if __name__ == '__main__':
    rows = json.loads((Z/'manifest.json').read_text())
    with Pool(8) as P: res = P.map(one, rows)
    prev = json.load(open(sys.argv[2]))
    kc = {}
    for nm, c in prev['known']: kc.setdefault(c, []).append(nm)
    for r in prev['res']: kc.setdefault(r['canon'], []).append('fib:'+r['graph'])
    newc = {}
    for r in res:
        newc.setdefault(r['canon'], []).append(r['graph'])
        print(r['graph'], r['donor'], 'rebuilt', r['rebuilt'], 'srg', r['srg'], 'donor_srg', r['donor_srg'], 'aut', r['aut'], 'clash', kc.get(r['canon']))
    print('distinct', len(newc), 'of', len(res))
    json.dump(res, open(sys.argv[3], 'w'), indent=1)
