"""Write and check the twelve regular Cayley realizations of each graph."""
from pathlib import Path
from collections import Counter
import csv,json,re,sys
import numpy as np
here=Path(__file__).resolve().parent; out=here/'degree555'
old=here.parent/'nl15_extensions_20261211'
sys.path.insert(0,str(old))
from group_split import groups,left

def main():
    carriers=[]
    for line in (old/'normalizations.txt').read_text().splitlines():
        m=re.fullmatch(r'(\d+) (\d+) (\d+) (\[.*?\]) (\[.*\])',line);assert m
        side,h,gid=map(int,m.group(1,2,3))
        carriers.append((side,gid,json.loads(m[4]),np.array(json.loads(m[5]))))
    tbl={g:left(v) for g,v in groups({x[1] for x in carriers}).items()}
    inv={g:np.argmin(t,axis=1) for g,t in tbl.items()}
    ident=np.arange(1296)==0
    count=Counter()
    with (out/'pds.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['n','gid','k','lam','mu','graph_class','hyperplane_normal','pds_set'])
        for _,_,pair in json.loads((out/'seeds.json').read_text()):
            for side,name in enumerate(pair):
                indices=np.loadtxt(out/(name+'.txt'),int)
                for sd,g,norm,perm in carriers:
                    if side!=sd:continue
                    mm=np.isin(perm,indices).astype(np.int16)
                    assert not mm[0] and mm.sum()==555 and np.array_equal(mm,mm[inv[g]])
                    assert np.array_equal(mm@mm[tbl[g][inv[g]]],240-6*mm+315*ident)
                    w.writerow([1296,g,555,234,240,name,' '.join(map(str,norm)),' '.join(map(str,np.flatnonzero(mm)))])
                    count[g]+=1
    print('verified all differences',dict(sorted(count.items())),sum(count.values()))
if __name__=='__main__':main()
