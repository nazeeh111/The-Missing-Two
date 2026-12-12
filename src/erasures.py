"""Rational polytope audit in the D7 chamber. Standard library only."""
from itertools import combinations, product
from math import gcd, isqrt, prod

RAYS = [tuple([1]*i + [0]*(7-i)) for i in range(1,6)] + [(1,)*6+(-1,), (1,)*7]
SIGNS = [u for u in product((1,-1),repeat=7) if prod(u)==1]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def column(x):
    return tuple(dot(r,x) for r in RAYS)


C = [column(u) for u in SIGNS]
ABOVE = [{j for j,v in enumerate(C) if j!=i and all(b>=a for a,b in zip(u,v))}
         for i,u in enumerate(C)]
BELOW = [{j for j,x in enumerate(ABOVE) if i in x} for i in range(64)]


def frontier(m):
    return [i for i in range(64) if i not in m and ABOVE[i]<=m]


def tag(m):
    return '.'.join(''.join(str(j+1) for j,c in enumerate(SIGNS[i]) if c==-1) or '*'
                    for i in sorted(m) if not (BELOW[i]&m)) or '0'


def simplex():
    # Homogeneous vertices and bitsets of active inequalities of sum c <= 9/4.
    return {tuple(9*int(i==j) for i in range(7))+(4,): 255 ^ (1<<j)
            for j in range(7)} | {(0,)*7+(1,):127}


def cut(vertices, plane, bit):
    # Keep the negative side. Every cut edge shares at least six active
    # hyperplanes. Extra segments give harmless convex combinations.
    score = {u:dot(plane,u) for u in vertices}
    out = {u:b | (bit if score[u]==0 else 0) for u,b in vertices.items() if score[u]<=0}
    for v,f in score.items():
        if f<=0:
            continue
        for u,g in score.items():
            common = vertices[v] & vertices[u]
            if g>=0 or common.bit_count()<6:
                continue
            w = tuple(f*x-g*y for x,y in zip(u,v))
            h = gcd(*w)
            w = tuple(x//h for x in w)
            out[w] = out.get(w,0) | common | bit
    return out


def vertices(m):
    v = simplex()
    for i in frontier(m):
        v = cut(v, C[i]+(-3,), 1<<(8+i))
    for i in sorted(m):
        if not BELOW[i]&m:
            v = cut(v, tuple(-t for t in C[i])+(3,), 1<<(8+i))
    return v


def long_points(v):
    for row in v:
        y = tuple(dot(row[:-1],q) for q in zip(*RAYS))
        if dot(y,y)>=7*row[-1]**2 and y!=(row[-1],)*7:
            yield row,y


def cap_cut(v,f,m,j):
    # Cut on f.y <= a rational upper rounding of |f| sqrt(3+4/(m+1)).
    scale = 10**6
    a = isqrt(dot(f,f)*(3*m+7)*scale**2//(m+1))+1
    return cut(v,tuple(t*scale for t in column(f))+(-a,),1<<(72+j))


def cap(v,f,m):
    return not any(long_points(cap_cut(v,f,m,0)))


def linear(v,i):
    f = [0]*7
    f[i-1:i+2]=[2,5,8]
    z = cut(v,column(f)+(-15,),1<<72)
    return all(dot(y,y)==7*r[-1]**2 and dot(y,f)==15*r[-1] for r,y in long_points(z))


def ideals(limit):
    sets = {frozenset()}
    for k in range(limit+1):
        for m in sorted(sets,key=lambda t:sorted(t)):
            yield tag(m),m
        sets = {m|{i} for m in sets for i in frontier(m)}


def verify():
    # One test per word. A vertical bar is a disjunction of strict cap tests.
    table = {
        '0':'X', '*':'X', '67':'X', '57':'X', '47':'X',
        '56':'T1 L2', '56.47':'T1 L1', '37':'F1 B6 U7',
        '46':'T1 L1', '56.37':'T1|F1 B6 U7', '27':'C6 U7',
        '45':'T1|W2 L1', '46.37':'T1|F1 B6', '56.27':'C6 T1|U7', '17':'U7',
        '4567':'L1', '45.37':'T1|W2', '36':'P2', '46.27':'C6', '56.17':'U7'
    }
    seen=set()
    total=0
    for name,m in ideals(8):
        if name in seen:
            raise ArithmeticError("unexpected repeated ideal label")
        seen.add(name)
        v=vertices(m)
        centers = {'T':(1,1,1,1,0,0,0), 'U':(1,1,1,1,1,1,-1),
                   'B':(2,3,2,2,2,2,-2), 'C':(3,2,2,2,2,2,-2),
                   'F':(3,3,2,2,2,2,-2), 'W':(5,5,5,1,1,1,1),
                   'P':tuple(map(sum,zip(*(SIGNS[i] for i in m))))}
        for claim in table[name].split():
            if claim.startswith('L'):
                ok=linear(v,int(claim[1]))
            else:
                w=v
                if claim!='X':
                    for j,test in enumerate(claim.split('|')):
                        w=cap_cut(w,centers[test[0]],int(test[1:]),j)
                ok=not any(long_points(w))
            if not ok:
                raise ArithmeticError((name,claim))
            total+=1
        print(f'{len(m)} {name:<7} {table[name]}')
    if seen!=set(table):
        raise ArithmeticError('incomplete chamber enumeration')
    print(f'{len(seen)} ideals, {total} exact tests passed.')


if __name__=='__main__':
    verify()
