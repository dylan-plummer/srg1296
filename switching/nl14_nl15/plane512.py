"""All 512 unions of B-cosets for donor IX.18 (gauge of plane_518): admissibility and bliss classes."""
import sys, json, os
from pathlib import Path
import numpy as np
from multiprocessing import Pool
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check import canon, T, H, B, BI, TI, srg_ok
sys.path.insert(0, str(B/'work'/'nl15_extensions_20261211'))
from bridge import donor
Z = Path(sys.argv[1]); row = next(r for r in json.loads((Z/'manifest.json').read_text()) if r['graph'] == 'plane_518_01')
X = donor(B/'srg1296'/'connsets'/(row['source']+'.txt')).astype(np.uint8); A = X[BI, TI].astype(float)
sub = T[row['subgroup']]; ids = np.full(81, -1); c = 0
for i in range(81):
    if ids[i] >= 0: continue
    ids[((sub+T[i]) % 3) @ [27, 9, 3, 1]] = c; c += 1
e = np.ones(16); e[row['negative']] = -1; Q = H @ np.diag(e) @ H / 16
def one(mask):
    side = ((mask >> ids) & 1).astype(bool); U = np.eye(1296)
    for t in np.flatnonzero(side):
        idx = 81*np.arange(16)+t; U[np.ix_(idx, idx)] = Q
    A2 = U @ A @ U; R = np.rint(A2)
    ok = bool(np.abs(A2-R).max() < 1e-9 and np.isin(R, [0, 1]).all())
    if not ok: return mask, False, None
    R = R.astype(np.uint8)
    return mask, bool(srg_ok(R, 518, 202, 210)) if mask in (0, 1, 511) else True, canon(R)
if __name__ == '__main__':
    with Pool(8) as P: res = P.map(one, range(512), chunksize=4)
    from collections import Counter
    print('admissible', sum(r[1] for r in res), 'of 512')
    cl = Counter(r[2] for r in res if r[1]); print('classes', len(cl), sorted(cl.values()))
    json.dump(res, open(sys.argv[2], 'w'))
