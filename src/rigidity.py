"""Integer verification of local rigidity for the algebraic 68-point component.

No optimizer, input matrix or third-party package is needed. All matrices
used in the certificate are generated below from the isolated root.
"""
from itertools import combinations, product
from fractions import Fraction as Q
from math import isqrt
from algebraic import M,S,core,require

# An approximate positive stress. Keys are lexicographically first edges
# in the signed permutation orbits. We check every residual directly.
WEIGHTS = {
 (0,1):2230580447, (0,3):4254866898, (0,5):100000000, (0,6):100000000,
 (0,16):7553511984, (0,34):1063746765, (0,48):357222940, (0,50):703609456,
 (0,65):2188866760, (16,17):2044310276, (16,19):3851751919,
 (16,21):100000000, (16,22):100000000, (16,33):525894470,
 (16,34):100000000, (16,56):1000001592, (16,58):152131397,
 (16,67):2237722670, (32,48):595441257, (32,56):100000000,
 (32,58):1008752463, (32,66):152200954, (48,56):2388658248,
 (48,64):2211540541, (56,66):2269064765, (64,66):13080159259,
}
W=10**8


def action(z,a,b,swap):
    x,y,r,s,h,p,q=z
    for _ in range(a):
        x,y,h=-y,x,-h
    for _ in range(b):
        r,s,h=-s,r,-h
    if swap:
        x,y,r,s=r,s,x,y
    return x,y,r,s,h,p,q


def stress(x,Z,edges):
    loc={tuple(row):i for i,row in enumerate(Z)}
    permutations=[[loc[action(z,a,b,c)] for z in Z]
                  for a,b,c in product(range(4),range(4),range(2))]
    deg=[0]*68
    sums=[0]*68
    forces=[[0]*7 for _ in Z]
    used=set()
    for i,j in edges:
        key=min(tuple(sorted((p[i],p[j]))) for p in permutations)
        used.add(key)
        weight=WEIGHTS[key]
        require(W<=weight<=131*W,'stress weight')
        for u,v in [(i,j),(j,i)]:
            deg[u]+=1
            sums[u]+=weight
            for k in range(7):
                forces[u][k]+=weight*Z[v][k]
    require(used==set(WEIGHTS) and max(deg)==25,'orbit or degree')
    t=round(Q(x[0]*M,S))
    require(0<t<M,'cosine proxy')
    bound=max(abs(M*forces[i][k]-t*sums[i]*Z[i][k])
              for i in range(68) for k in range(7))
    # Bound computed residual on Z/M, then transfer to the exact root.
    worst=Q(bound,M*M*W)+Q(2*max(sums),M*W)
    require(22*worst<Q(1,1000),'positive stress residual')
    degree=Q(max(sums),W)
    require(degree<=504 and 1000*t<453*M and 22*worst<Q(1,10**6),'printed stress estimates')
    print('26 edge types, max weighted degree',degree,'residual bound',22*worst)
    return Q(98,1000)*2/(26+(1+Q(t,M))*degree)


def rigidity(Z,edges,hundredths=10):
    n=7*len(Z)
    require(n in (476,546) and hundredths in (7,10),'matrix size or shift')
    shift=Q(hundredths,100)**2
    G=[[0]*n for _ in range(n)]
    def add(line):
        nonzero=[(i,v) for i,v in line if v]
        for i,v in nonzero:
            r=G[i]
            for j,w in nonzero:
                if i>=j:
                    r[j]+=v*w
    def slot(i,x):
        return [(7*i+k,t) for k,t in enumerate(x)]
    for i,row in enumerate(Z):
        add(slot(i,row))
    for i,j in edges:
        add(slot(i,Z[j])+slot(j,Z[i]))
    for j,k in combinations(range(7),2):
        add([(7*i+j,row[k]) for i,row in enumerate(Z)]
            +[(7*i+k,-row[j]) for i,row in enumerate(Z)])
    # Compute a lower triangular integer factor for G - shift M^2 I,
    # bounding every entry of its exact symmetric residual as we go.
    factor=[]
    errors=[0]*n
    for i in range(n):
        r=[]
        for j in range(i):
            h=factor[j]
            z=G[i][j]-sum(a*b for a,b in zip(r,h))
            pivot=h[-1]
            v=(z+pivot//2)//pivot
            r.append(v)
            residual=abs(z-v*pivot)
            errors[i]+=residual
            errors[j]+=residual
        d=G[i][i]-hundredths**2*M*M//10000-sum(a*a for a in r)
        require(d>0,'factorization pivot')
        v=isqrt(d)
        errors[i]+=d-v*v
        factor.append(r+[v])
    require(max(errors)*10**6<M*M,'factorization error')
    print(n,'columns, Gram residual infinity norm at most',Q(max(errors),M*M))
    require((Q(10*hundredths-1,1000)+Q(600,M))**2<shift-Q(1,10**6),
            'singular value margin')


if __name__=='__main__':
    x,X,Z,edges=core()
    radius=stress(x,Z,edges)
    rigidity(Z,edges)
    print('Lower bound on nonzero displacement modulo rotations',radius,
          '>',radius.numerator*10**7//radius.denominator,'/ 10^7')
    require(radius>Q(1,4000),'radius')
