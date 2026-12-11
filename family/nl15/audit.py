"""Read the two graph6 exports independently with NetworkX, nauty and bliss."""
from pathlib import Path
import hashlib
import json
import networkx as nx
import igraph
import pynauty
from collections import Counter
HERE=Path(__file__).resolve().parent


def canon(path):
    data=path.read_bytes()
    G=nx.from_graph6_bytes(data.strip())
    assert len(G)==1296 and G.number_of_edges()==359640
    nb=[sum(1<<int(x) for x in G[u]) for u in range(len(G))]
    count=Counter()
    for u,n in enumerate(nb):
        assert n.bit_count()==555
        for v in range(u):
            common=(n&nb[v]).bit_count()
            assert common==(234 if n>>v&1 else 240)
            count[common]+=1
    ng=pynauty.Graph(1296,adjacency_dict={i:list(G[i]) for i in G})
    _,fac,exp,_,orbits=pynauty.autgrp(ng)
    order=int(round(fac))*10**int(exp)
    g=igraph.Graph(1296,G.edges())
    assert orbits==1 and g.count_automorphisms(sh="fl")==order
    return pynauty.certificate(ng),dict(aut_order=order,edge_pairs=count[234],nonedge_pairs=count[240],sha256=hashlib.sha256(data).hexdigest())

if __name__=='__main__':
    c1,r1=canon(HERE/'srg1296_555_234_240_class1.g6')
    c2,r2=canon(HERE/'srg1296_555_234_240_class2.g6')
    results=dict(original=r1,dual=r2,isomorphic=c1==c2)
    print(json.dumps(results,indent=2))
    (HERE/'audit.json').write_text(json.dumps(results,indent=2)+'\n')
