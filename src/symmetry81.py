"""Permutation action on the 78 algebraic directions of the 81-point example."""
from cells81 import system, require
from rigidity import action


def permutations():
    _,X,_=system()
    def label(row):
        return tuple(tuple(sorted(u.items())) for u in row)
    loc={label([2*v for v in row]):i for i,row in enumerate(X)}
    def mix(row):
        # Twice the complex Hadamard operation with phase pi/4 on C^2,
        # and twice a reflection on the plane with scaled sixth coordinate.
        a,b,c,d,x,y,z=row
        return [a-b+c-d,a+b+c+d,a-b-c+d,a+b-c-d,x+y,3*x-y,2*z]
    generators=[tuple(loc[label(mix(z))] for z in X)]
    for a,b,c in [(1,0,0),(0,1,0),(0,0,1)]:
        generators.append(tuple(loc[label([2*q for q in action(z,a,b,c)])] for z in X))
    ident=tuple(range(78))
    group={ident}
    pending=[ident]
    while pending:
        w=pending.pop()
        for g in generators:
            v=tuple(g[j] for j in w)
            if v not in group:
                group.add(v)
                pending.append(v)
    require(len(group)==96 and all(tuple(sorted(g))==ident for g in group),'action')
    require([len({g[i] for g in group}) for i in (0,24,48,72,75)]==[24,24,24,3,3],
            'vertex orbits')
    return group


def orbits(edges):
    group=permutations()
    result={}
    for i,j in edges:
        e=min(tuple(sorted((g[i],g[j]))) for g in group)
        result.setdefault(e,[]).append((i,j))
    return result


WEIGHTS = {
    (0,1):90043464907, (0,3):10000000000, (0,5):10000000000,
    (0,24):479872185678, (0,50):45924636736, (0,73):336517460753,
    (24,25):83109599865, (24,48):22278913561, (24,49):36865051992,
    (24,76):352122848125, (48,75):30947624668, (72,75):2012193103554}


def verify(centre,Z,edges):
    from fractions import Fraction as Q
    from cells81 import M,S
    from rigidity import rigidity
    W=10**10
    t=round(Q(centre[0]*M,S))
    parts=orbits(edges)
    require(set(parts)==set(WEIGHTS),'edge orbits')
    require(sorted(map(len,parts.values()))==[3,24,24,24,24,48,48,48,96,96,96,96],
            'orbit sizes')
    forces=[[0]*7 for _ in Z]
    degree=[0]*len(Z)
    for key,E in parts.items():
        w=WEIGHTS[key]
        require(w>=W,'nonpositive stress')
        for i,j in E:
            for a,b in ((i,j),(j,i)):
                degree[a]+=w
                for c in range(7):
                    forces[a][c]+=w*Z[b][c]
    largest=Q(max(degree),W)
    worst=max(abs(M*forces[i][j]-t*degree[i]*Z[i][j])
              for i in range(len(Z)) for j in range(7))
    residual=24*(Q(worst,M*M*W)+2*largest/M)
    require(largest<790 and residual<Q(1,10**6) and 0<1000*t<453*M,'stress bound')
    require(Q(136,1000)/(26+Q(1453,1000)*790)>Q(1,9000),'local radius')
    print('96 symmetries, 12 edge orbits, max weighted degree',largest,
          'stress residual at most',residual,flush=True)
    rigidity(Z,edges,7)


if __name__=='__main__':
    from cells81 import check
    verify(*check())
