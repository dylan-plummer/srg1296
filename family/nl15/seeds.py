"""Construct the 555 neighbors of zero from eight ternary projective masks."""
from itertools import product

B=list(product(range(2),repeat=4))
T=list(product(range(3),repeat=4))
P=[v for v in T if any(v) and next(x for x in v if x)==1]
A=((0,1,0,0),(1,1,0,0),(0,0,1,0),(0,0,0,1))
M=((2,2,2,0),(1,0,1,2),(0,0,1,0),(0,0,0,1))
MASKS=(0x17cfad7b,0x1c7007f,0x4642942a14,0x88c4518624,
       0x7d95880aa9,0x18a28bf60d,0x1a91c5a4d6,0xb1360b5946)


def transform(x,m,p):
    return tuple(sum(a*row[i] for a,row in zip(x,m))%p for i in range(4))


def connection_set():
    D=set()
    for label,mask in enumerate(MASKS):
        points=[p for i,p in enumerate(P) if (mask>>i)&1]
        points+=[tuple(-a%3 for a in p) for p in points]
        if label in (1,2,3):
            points.append((0,0,0,0))
        b=B[label]
        for _ in range(3):
            D.update(81*B.index(b)+T.index(t) for t in points)
            b=transform(b,A,2)
            points=[transform(t,M,3) for t in points]
    return D


if __name__=="__main__":
    for x in sorted(connection_set()):
        print(x)
