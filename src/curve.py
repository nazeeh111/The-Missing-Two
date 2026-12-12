"""Completion size and explicit replacements on any subset of signed axes."""
from itertools import combinations, product
from math import comb
from pathlib import Path

LABELS = tuple(i*s for i in range(1,9) for s in (-1,1))


def capacity(vacant):
    r=len(vacant)
    pairs=sum(i>0 and -i in vacant for i in vacant)
    return max(2*r,comb(r,2)-pairs)


def split(u, s):
    row=[0]*8
    row[abs(u)-1]='0:1' if u>0 else '0:-1'
    row[abs(u)%8]=s
    return row


def edge(u,v):
    row=[0]*8
    for w in (u,v):
        row[abs(w)-1]=1 if w>0 else -1
    return row


def replacements(vacant):
    if not set(vacant)<=set(LABELS) or len(set(vacant))!=len(vacant):
        raise ValueError('invalid or repeated signed label')
    if capacity(vacant)==2*len(vacant):
        return [split(u,s) for u in vacant for s in (-1,1)]
    return [edge(u,v) for u,v in combinations(vacant,2) if u!=-v]


def audit():
    # Test both families on the union of all replacements of that type.
    # Every smaller set inherits the tested products.
    from build import axes, hemicube
    import sys
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
    from quadratic import verify_rows
    def test(points):
        verify_rows([','.join(map(str,v)) for v in points],len(points),8,3,1,4)
    for repl in ([split(u,s) for u in LABELS for s in (-1,1)],
                 [edge(u,v) for u,v in combinations(LABELS,2) if u!=-v]):
        test(hemicube(8)+repl)
    # A split can only be blocked by its first signed coordinate.
    for u,s in product(LABELS,(-1,1)):
        other=[v for v in axes(8) if v[abs(u)-1]*u<=0]
        test(hemicube(8)+other+[split(u,s)])
    counts={}
    for r in range(17):
        for R in combinations(LABELS,r):
            p=sum(i in R and -i in R for i in range(1,9))
            e=sum(u!=-v for u,v in combinations(R,2))
            if e!=comb(r,2)-p or len(replacements(R))!=max(2*r,e):
                raise ArithmeticError(R)
            counts[r,p]=counts.get((r,p),0)+1
    if sum(counts.values())!=65536:
        raise ArithmeticError('missing cases')
    for (r,p),count in sorted(counts.items()):
        for f in range(r+1):
            # Upper bound for E(F) uses p-(r-f) surviving opposite pairs.
            h=comb(f,2)-max(0,p-r+f)
            raw=3*(r-f)+h
            if f==0:
                raw=2*r
            if f==1:
                raw=5*(r-1)//2
            if (r,p,f)==(6,3,2):
                raw-=1
            if raw>max(2*r,comb(r,2)-p):
                raise ArithmeticError((r,p,f))
    print('Verified all 65536 vacancy sets, both replacement families and size bounds.')


if __name__=='__main__':
    audit()
