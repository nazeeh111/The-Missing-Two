"""Recover the symmetry group of the dimension-sixteen sign blocks."""
from collections import Counter
from itertools import combinations,product
from blocks import SUPPORT


def run():
    B=[set((i+t)%16 for t in SUPPORT) for i in range(16)]
    C={frozenset(i for i in range(16) if j in B[i]):j for j in range(16)}
    if len(C)!=16 or any(not (2<=len(a&b)<=3) for a,b in combinations(B,2)):
        raise ArithmeticError('column or row intersections')
    if any(not (2<=len(a&b)<=3) for a,b in combinations(C,2)):
        raise ArithmeticError('pair coverage')
    if any((len(a&b)==2)!=((i-j)%16 in (2,8,14))
           for i,a in enumerate(B) for j,b in enumerate(B) if i!=j):
        raise ArithmeticError('graph')
    # Count length-four cycles through each edge on the eight-vertex graph.
    edges={frozenset([i,(i+j)%8]) for i in range(8) for j in (1,4)}
    counts=Counter()
    for i,j,k,l in product(range(8),repeat=4):
        if len({i,j,k,l})==4 and all(frozenset(pair) in edges for pair in
                                     ((i,j),(j,k),(k,l),(l,i))):
            counts[frozenset((i,j))]+=1
    if any(counts[e]!= (4 if abs(i-j)==4 else 2) for e in edges for i,j in [tuple(e)]):
        raise ArithmeticError('cycle counts')
    good=set()
    for shift_even,shift_odd,flip,a,b in product(range(8),range(8),range(2),(-1,1),(-1,1)):
        perm=[]
        for i in range(16):
            q,r=divmod(i,2)
            pos=(b*q+shift_odd) if r else (a*q+shift_even)
            perm.append(2*(pos%8)+(r^flip))
        images=[frozenset(perm[t] for t in c) for c in C]
        if set(images)==set(C):
            good.add(tuple(C[c] for c in images))
    if good!={tuple((i+j)%16 for i in range(16)) for j in range(16)}:
        raise ArithmeticError('column-preserving permutations')
    pivots={}
    for block in B:
        y=sum(1<<i for i in block)
        while y:
            p=y.bit_length()-1
            if p not in pivots:
                pivots[p]=y
                break
            y^=pivots[p]
    if len(pivots)!=16:
        raise ArithmeticError('binary rank')
    print('All 512 block permutations tested, 16 cyclic symmetries, binary rank 16.')


if __name__=='__main__':
    run()
