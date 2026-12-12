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
            # Adjacent vertices span a face with no third vertex.
            if any(mask & common == common for point,mask in vertices.items()
                   if point!=u and point!=v):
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
    num = dot(f,f)*(3*m+7)*scale**2
    a = isqrt(num//(m+1))
    if a*a*(m+1)<num:
        a+=1
    return cut(v,tuple(t*scale for t in column(f))+(-a,),1<<(72+j))


def linear(v,i,j):
    f = [0]*7
    f[i-1:i+2]=[2,5,8]
    z = cut(v,column(f)+(-15,),1<<(72+j))
    return all(dot(y,y)==7*r[-1]**2 and dot(y,f)==15*r[-1] for r,y in long_points(z))


def ideals(limit):
    sets = {frozenset()}
    for k in range(limit+1):
        for m in sorted(sets,key=lambda t:sorted(t)):
            yield tag(m),m
        sets = {m|{i} for m in sets for i in frontier(m)}


def verify():
    # One test per word. A vertical bar permits either test, including a weak linear one.
    table = {
        '0':'X',
        '*':'X',
        '67':'X',
        '57':'X',
        '47':'X',
        '56':'T1 L2',
        '56.47':'T1 L2',
        '37':'F1 B5 U6',
        '46':'T1 L1 V1|L2',
        '56.37':'T1|F1 T1|B5 T1|U6 F1|L2 B5|L2',
        '27':'C5 U6',
        '45':'L1',
        '46.37':'T1|F1 T1|B5 T1|U6 F1|L2 B5|L2',
        '56.27':'C5 T1|U6',
        '17':'U6',
        '4567':'L1',
        '45.37':'F1|L1 B5|L1',
        '36':'P2 C5 B5|J1 E5|F1',
        '46.27':'C5 T1|U6',
        '56.17':'U6',
        '4567.37':'F1|L1',
        '45.36':'F1|L1',
        '45.27':'C5',
        '36.27':'C5',
        '46.17':'U6',
    }
    centers = {
        'T':(1, 1, 1, 1, 0, 0, 0),
        'V':(1, 1, 1, 0, 1, 0, 0),
        'U':(1, 1, 1, 1, 1, 1, -1),
        'B':(2, 3, 2, 2, 2, 2, -2),
        'C':(3, 2, 2, 2, 2, 2, -2),
        'E':(2, 3, 2, 2, 2, -2, 2),
        'F':(3, 3, 1, 1, 1, 1, -1),
        'J':(3, 3, 1, 1, 1, -1, 1),
        'P':(2, 2, 1, 1, 1, 0, 0),
    }

    seen=set()
    total=0
    for name,m in ideals(9):
        if name in seen:
            raise ArithmeticError("unexpected repeated ideal label")
        seen.add(name)
        v=vertices(m)
        for claim in table[name].split():
            w=v
            for j,test in enumerate(claim.split('|')):
                if test[0]=='L':
                    ok=linear(w,int(test[1]),j)
                    break
                if test!='X':
                    w=cap_cut(w,centers[test[0]],int(test[1:]),j)
            else:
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
