"""Complete enumeration at one fixed pair of zero slices and one cyclic symmetry."""
import json
import hashlib
import sys
import tempfile
import subprocess
from pathlib import Path
from large333 import write_table,reconstruct
from enumerate_pins import OUT,all_completions,models,np
from line import joins
from fourier import dual

def census(m,rows,cols,R,K,Z,q,B,T,secs):
    M=[(s,a) for s,a,ms,d in rows]
    J=[{int(mask):j for j,mask in enumerate(row[2][rr])} for row,rr in zip(rows,R)]
    od=OUT/'census555';od.mkdir(exist_ok=True)
    with tempfile.NamedTemporaryFile() as f:
        write_table(f,rows,R,K);f.flush()
        with subprocess.Popen(['/tmp/srg1296_multi_join',f.name,'10000',str(secs)],stdin=subprocess.PIPE,stdout=subprocess.PIPE,text=True) as proc:
            for orb in orbits:
                i=orb['rep'];pin=hits[i];args=[]
                for key,mask in sorted(pin.items()):
                    j=M.index(key)
                    if mask not in J[j]:break
                    args.extend([j,J[j][mask]])
                else:
                    print(len(pin),*args,file=proc.stdin,flush=True)
                    ss=[]
                    while True:
                        record=proc.stdout.readline().split()
                        if not record:raise RuntimeError('missing reply')
                        if record[0]!='S':break
                        D=reconstruct(m,rows,R,Z,q,B,T,record[1:])
                        ss.append([format(sum(1<<int(h) for h in np.flatnonzero(mask)),'x') for mask in D])
                    assert len(ss)==int(record[1])
                    if ss:(od/f'{i}.json').write_text(json.dumps(ss)+'\n')
                    print(i,orb['size'],*record,flush=True)
                    continue
                print(i,orb['size'],'DONE 0 0',flush=True)
            proc.stdin.close()
    return 'FINISHED',len(orbits)
if __name__=='__main__':
    m=15;r=models(m)[19];n=0x9e53b1d6a4;hits=joins(m,r,n)
    orbits=json.loads((OUT/'pins_orbits.json').read_text())
    print(all_completions(m,r,n,30,table_solver=census),flush=True)
