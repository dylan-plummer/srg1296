"""Independently verify the new graphs, identify all their regular PDSs, and export."""
from pathlib import Path
from collections import Counter
import csv
import hashlib
import json
import re
import sys

import numpy as np
import networkx as nx
import igraph
import pynauty

HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'open_srg_20261211'/'nl15_construction'
sys.path.insert(0,str(BASE))
import build
from group_split import groups,left


def main():
    folder=HERE/'m15'; build.HERE=folder
    manifest=json.loads((folder/'manifest.json').read_text())
    carriers=[]
    for line in (HERE/'normalizations.txt').read_text().splitlines():
        m=re.fullmatch(r'(\d+) (\d+) (\d+) (\[.*?\]) (\[.*\])',line)
        assert m
        side,h,gid=map(int,m.group(1,2,3))
        carriers.append((side,h,gid,json.loads(m[4]),np.array(json.loads(m[5]))))
    grps=groups(set(x[2] for x in carriers))
    tbl={k:left(g) for k,g in grps.items()}
    verified=[]
    with (folder/'pds.csv').open('w',newline='') as db:
        w=csv.writer(db);w.writerow(['n','gid','k','lam','mu','graph_class','hyperplane_normal','pds_set'])
        for key,entry in manifest.items():
            s=entry['key']; indices=np.loadtxt(folder/(s+'.txt'),int)
            D=set(map(int,indices))
            rec=build.verify_export(D,s+'_555')
            blob=(folder/(s+'_555.g6')).read_bytes()
            g=nx.from_graph6_bytes(blob.strip())
            adj=[sum(1<<v for v in g[u]) for u in range(1296)]
            assert len(adj)==1296 and all(x.bit_count()==555 for x in adj)
            assert all((adj[i]&adj[j]).bit_count()==(234 if (adj[i]>>j)&1 else 240) for i in range(1296) for j in range(i))
            G=pynauty.Graph(1296,adjacency_dict={i:list(g[i]) for i in g})
            assert hashlib.sha256(pynauty.certificate(G)).hexdigest()==key
            assert igraph.Graph(1296,g.edges()).count_automorphisms()==entry['automorphisms']==7776
            assert Counter(build.fourier(D))=={555:1,15:740,-21:555}
            partner=manifest[next(k for k,v in manifest.items() if v['matched_triple']==entry['matched_triple'] and v['dual']!=entry['dual'])]['key']
            assert set(np.flatnonzero(np.array(build.fourier(D))==-21))==set(np.loadtxt(folder/(partner+'.txt'),int))
            for side,h,gid,normal,perm in carriers:
                if side!=entry['dual']:continue
                ix=np.flatnonzero(np.isin(perm,indices));T=tbl[gid];inv=np.argmin(T,axis=1)
                F=np.zeros(1296,int);F[ix]=1
                assert F.sum()==555 and np.array_equal(F,F[inv])
                assert np.array_equal(F@F[T[inv]],240-6*F+315*(np.arange(1296)==0))
                w.writerow([1296,gid,555,234,240,s,' '.join(map(str,normal)),' '.join(map(str,ix))])
            verified.append(dict(graph=s,dual=partner,sha256=rec['graph6_sha256'],certificate_sha256=key,
                                 common_neighbor_maximum_on_triangle=rec['triangle_max'],automorphisms=7776,
                                 pairs_checked=839160))
            print(s,partner,rec['triangle_max'],flush=True)
    (folder/'verified.json').write_text(json.dumps(verified,indent=2)+'\n')

if __name__=='__main__':
    main()
