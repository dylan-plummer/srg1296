"""Check that Golubyatnikov's graphs (arXiv:2611.39547; repo GolubyatnikovMikhail/srg1296) are layered blow-ups:
vertex 432*layer + 3*point + fibre; cells = consecutive triples. Prints edge counts inside cells, between cells of
the same layer, and between cells of different layers.  Usage: python golubyatnikov_layers.py file.g6 ..."""
import sys
from collections import Counter
import numpy as np
def g6(path):
    b = open(path, 'rb').read().strip(); n = 1296; assert b[:4] == b'~?SO'
    bits = np.unpackbits(np.frombuffer(b[4:], np.uint8) - 63).reshape(-1, 8)[:, 2:].ravel()[:n*(n-1)//2]
    A = np.zeros((n, n), int); I, J = [], []
    for j in range(1, n): I.extend(range(j)); J.extend([j]*j)
    A[I, J] = bits; return A | A.T
for f in sys.argv[1:]:
    A = g6(f); idx = np.arange(1296); M = np.zeros((1296, 432), int); M[idx, idx//3] = 1
    B = M.T @ A @ M; L = np.arange(432)//144; same = L[:, None] == L[None, :]; d = np.eye(432, dtype=bool)
    print(f, 'degree', A[0].sum(), 'inside cells', dict(Counter(np.diag(B)//2)), 'same layer', dict(Counter(B[same & ~d])),
          'different layers', dict(Counter(B[~same])))
