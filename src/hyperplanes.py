"""Independent finite check by intersecting seven hyperplanes, without clipping.
Read masks and reference tests from the manuscript. Standard library only.
"""
from itertools import product, combinations
from math import isqrt
from pathlib import Path
import re


def read_paper(name):
    root = Path(__file__).resolve().parents[1]
    # The arXiv bundle keeps the supplement in anc/ and TeX at the top.
    path = root.parent/name if root.name == "anc" and not (root/"paper").exists() else root/"paper"/name
    return path.read_text(encoding="utf-8")


def inner(v,u):
    return sum(x*y for x,y in zip(v,u,strict=True))


def solve(rows):
    # Eliminate over the integers, then back-substitute with a common denominator.
    a=[list(row) for row in rows]
    d=len(rows)
    for j in range(d):
        p=next((l for l in range(j,d) if a[l][j]),None)
        if p is None:
            return None
        a[j],a[p]=a[p],a[j]
        for l in range(j+1,d):
            if a[l][j]:
                r,s=a[j][j],a[l][j]
                for h in range(j,d+1):
                    a[l][h]=r*a[l][h]-s*a[j][h]
    z=[]
    den=1
    for j in reversed(range(d)):
        top=den*a[j][-1]-inner(a[j][j+1:d],z)
        z=[top]+[a[j][j]*k for k in z]
        den*=a[j][j]
    return (z,den) if den>0 else ([-k for k in z],-den)


def run():
    rays=[[1]*j+[0]*(7-j) for j in range(1,6)]+[[1]*6+[t] for t in (-1,1)]
    def values(v):
        return tuple(inner(v,r) for r in rays)
    signs={''.join(str(i+1) for i,z in enumerate(row) if z<0) or '*':row
           for row in product((-1,1),repeat=7) if row.count(-1)%2==0}
    h={p:values(s) for p,s in signs.items()}
    above={p:{q for q in h if q!=p and all(a<=b for a,b in zip(h[p],h[q]))} for p in h}
    manuscript=read_paper("erasures.tex")
    families={frozenset()}
    for i in range(9):
        families |= {m|{p} for m in families for p in h if above[p]<=m}
    n=0
    for size,tag,tests in re.findall(r'^(\d) & \$(.*?)\$ & (.*)\\\\',manuscript,re.M):
        generators=[] if tag==r'\varnothing' else tag.split(',')
        mask=frozenset(generators).union(*(above[p] for p in generators))
        if len(mask)!=int(size):
            raise ValueError(tag)
        families.remove(mask)
        constraints=[tuple(-x for x in h[p])+(-3,) for p in generators]
        constraints.extend(h[p]+(3,) for p in h.keys()-mask if above[p]<=mask)
        constraints.append((4,)*7+(9,))
        centers={
            'P':[2, 2, 1, 1, 1, 0, 0],
            'J':[3, 3, 1, 1, 1, -1, 1],
            'F':[3, 3, 1, 1, 1, 1, -1],
            'E':[2, 3, 2, 2, 2, -2, 2],
            'C':[3, 2, 2, 2, 2, 2, -2],
            'B':[2, 3, 2, 2, 2, 2, -2],
            'U':[1, 1, 1, 1, 1, 1, -1],
            'V':[1, 1, 1, 0, 1, 0, 0],
            'T':[1, 1, 1, 1, 0, 0, 0],
        }
        for part in tests.replace('$','').replace('\\','').split(', '):
            planes=constraints.copy()
            linear=None
            if part!='excluded':
                for item in part.split('|'):
                    if item.startswith('L_'):
                        i=int(item[2:])-1
                        linear=[0]*7
                        linear[i:i+3]=[2,5,8]
                        planes.append(values(linear)+(15,))
                    else:
                        f,m=item.split(':')
                        w=centers[f]
                        k=int(m)+1
                        # ceil(sqrt(r/k)) = floor(sqrt((r-1)/k))+1 for r>0
                        r=10**12*inner(w,w)*(3*k+4)
                        lim=isqrt((r-1)//k)+1
                        planes.append(tuple(10**6*b for b in values(w))+(lim,))
            # Other active constraints set the omitted chamber variables to zero.
            for k in range(1,min(7,len(planes))+1):
                for active in combinations(planes,k):
                    for jj in combinations(range(7),k):
                        result=solve([[r[j] for j in jj]+[r[-1]] for r in active])
                        if result is None:
                            continue
                        c,d=result
                        if min(c)<0 or any(sum(a*r[j] for a,j in zip(c,jj))>d*r[-1]
                                            for r in planes):
                            continue
                        y=[sum(a*rays[j][l] for a,j in zip(c,jj)) for l in range(7)]
                        if linear and inner(linear,y)==15*d and inner(y,y)==7*d*d:
                            continue
                        if inner(y,y)>=7*d*d and y!=[d]*7:
                            raise ArithmeticError((tag,part,y,d))
            n+=1
    if families or n!=46:
        raise ValueError((families,n))
    print('Verified all upper sets and all 46 printed tests by direct intersection.')


if __name__=='__main__':
    run()
