"""Check all 168 exported connection sets using GAP and NumPy."""
import argparse
import csv
from collections import Counter
from pathlib import Path
import shutil
import numpy as np
import group_split

HERE=Path(__file__).resolve().parent

def verify(gap):
    group_split.GAP=gap
    with (HERE/'m15'/'pds.csv').open() as file:
        records=list(csv.DictReader(file))
    ids={int(r['gid']) for r in records}
    generators=group_split.groups(ids)
    summary=Counter()
    seen=set()
    for gid in sorted(ids):
        table=group_split.left(generators[gid])
        inverse=np.argmin(table,axis=1)
        for rec in records:
            if int(rec['gid'])!=gid:continue
            indices=tuple(map(int,rec['pds_set'].split()))
            assert len(set(indices))==len(indices)==555 and 0 not in indices
            key=gid,tuple(sorted(indices));assert key not in seen;seen.add(key)
            D=np.zeros(1296,np.int16);D[list(indices)]=1
            assert np.array_equal(D,D[inverse])
            counts=D[table[np.ix_(inverse[list(indices)],np.arange(1296))]].sum(axis=0)
            expected=240-6*D;expected[0]=555
            assert np.array_equal(counts,expected)
            summary[gid,rec['graph_class']]+=1
    assert len(seen)==168
    for gid,expected in ((3609,1),(3608,7),(1881,3),(3050,1)):
        assert [summary[gid,f'class_{i:03d}'] for i in range(1,15)]==[expected]*14
        print(f'SmallGroup(1296,{gid}) verified {14*expected} connection sets',flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--gap',default=shutil.which('gap') or group_split.GAP)
    verify(parser.parse_args().gap)
