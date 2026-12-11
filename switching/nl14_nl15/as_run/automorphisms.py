"""Full automorphism group orders and vertex orbits with nauty."""
import pynauty,hashlib,json
from verify_switches import D,read_graph
from collections import Counter
def main():
    rows=json.loads((D/'manifest.json').read_text());out=[];seen=set()
    for r in rows:
        _,A=read_graph(D/r['folder']/(r['graph']+'.g6'))
        g=pynauty.Graph(1296,adjacency_dict={i:[j for j in range(1296) if a>>j&1] for i,a in enumerate(A)})
        _,m,e,ors,_=pynauty.autgrp(g);aut=round(m*10**e);sizes=sorted(Counter(ors).values());cert=hashlib.sha256(pynauty.certificate(g)).hexdigest()
        assert len(sizes)>1 and cert not in seen;seen.add(cert)
        if 'automorphisms' in r:assert aut==r['automorphisms'] and cert==r['certificate']
        out.append(dict(graph=r['graph'],degree=r['degree'],order=aut,orbit_sizes=sizes,certificate=cert))
        print(r['graph'],aut,sizes,flush=True)
    (D/'automorphisms.json').write_text(json.dumps(out,indent=2)+'\n')
    print('full group order distributions',sorted(Counter((r['degree'],r['order']) for r in out).items()))
if __name__=='__main__':main()
