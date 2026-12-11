"""Verify every graph6 bit, every vertex pair and all Fourier dualities with integer arithmetic."""
import json
import sys
from pathlib import Path
from collections import Counter
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'nl15_extensions_20261211'))
import verify_release as v
v.DATA=here/'degree555'
rows=json.loads((v.DATA/'verified.json').read_text())
histograms=set()
for item in rows:
    G=v.check(item);N=sorted(map(int,(v.DATA/(item['graph']+'.txt')).read_text().split()))
    H=Counter((G[0]&G[a]&G[b]).bit_count() for i,a in enumerate(N) for b in N[:i] if G[a]>>b&1)
    assert {int(k):val for k,val in item['triangle_histogram'].items()}==H
    histograms.add(tuple(sorted(H.items())))
    print(item['graph'],item['dual'],item['pairs_checked'],flush=True)
assert len(histograms)==len(rows)
print('distinct triangle histograms',len(histograms),'pair counts',len(rows)*839160)
