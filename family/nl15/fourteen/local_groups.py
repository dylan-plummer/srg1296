"""Check which automorphisms of each vertex neighborhood extend to the full SRG."""
import json
from pathlib import Path
import igraph as ig
from seven_pairs import A, B, M, T, act
from cliques import contragredient
from verify_release import check

HERE=Path(__file__).resolve().parent
if __name__=='__main__':
    rows=json.loads((HERE/'m15'/'verified.json').read_text())
    for i,r in enumerate(rows):
        adj=check(r)
        N=[v for v in range(1296) if adj[0]>>v&1]
        edges=[(x,y) for x,v in enumerate(N) for y,u in enumerate(N[:x]) if adj[v]>>u&1]
        local=ig.Graph(len(N),edges)
        a,m=(contragredient(A,2),contragredient(M,3)) if i%2 else (A,M)
        perm={v:81*B.index(act(B[v//81],a,2))+T.index(tuple(-x%3 for x in act(T[v%81],m,3))) for v in N}
        assert set(perm)==set(perm.values())
        power=N.copy()
        for j in range(1,7):
            power=[perm[v] for v in power]
            if power==N:break
        assert j==6
        print(r['graph'],'local automorphisms',local.count_automorphisms(),'stabilizer image',j,flush=True)
