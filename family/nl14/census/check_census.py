"""Reconcile all nine enumerations and measure the old matching condition."""
from collections import Counter
import numpy as np
from normalizer import normalizer
from fourier import C, IDX, NEG, OUT, load


def main():
    reps,perm=normalizer()
    sets=np.unpackbits(np.fromfile(OUT/"graph_representatives.bin",np.uint8).reshape(-1,162),axis=1)
    universe=set(); patterns=Counter()
    projective=[i for i in range(1,81) if i<NEG[i]]
    for V in sets:
        images=set(map(bytes,np.packbits(V[reps][perm],axis=1)))
        assert len(images)==432 and universe.isdisjoint(images)
        universe |= images
        f=(V.reshape(16,81)@C//2)[:,projective]
        columns=f[1:,f[0]==-4]
        assert columns.shape==(15,24)
        kinds=Counter(tuple(sorted(abs(col[col!=0]).tolist())) for col in columns.T)
        assert set(kinds)<={(18,),(9,9,9,9)}
        patterns[kinds[(18,)]]+=1
    zero=load().ravel().copy()
    zero[81:]=0
    assert len(set(map(bytes,np.packbits(zero[reps][perm],axis=1))))==9
    assert len(universe)==34560
    for z in range(9):
        data=np.fromfile(OUT/f"labelled_zero{z}.bin",np.uint8).reshape(-1,162)
        keys=set(map(bytes,np.packbits(np.unpackbits(data,axis=1)[:,reps],axis=1)))
        assert len(keys)==len(data)==3840 and keys.issubset(universe)
        universe-=keys
    assert not universe
    print("9 disjoint zero fibres x 3840 = 34560 labelled solutions exactly match 80 disjoint linear orbits of size 432.")
    print("rank-eight matched counts per graph:",dict(patterns))


if __name__=="__main__":main()
