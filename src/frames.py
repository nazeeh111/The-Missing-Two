"""Recognize seven signed axes by incidence, then apply exact repair bounds."""
from fractions import Fraction as Q
from itertools import combinations
from math import gcd,lcm


def dot(x,y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def opposite(x):
    return tuple(-t for t in x)


def find(rows):
    """Rows are distinct, oriented primitive seven-dimensional integer vectors."""
    if len(rows)<14:
        return None
    pool=set(rows)
    candidates=sorted((u for u in pool if u>opposite(u) and opposite(u) in pool),
                      reverse=True)
    def extend(need,remaining):
        if not need:
            return ()
        for i,u in enumerate(remaining):
            if len(remaining)-i<need:
                break
            basis=extend(need-1,[v for v in remaining[i+1:] if not dot(u,v)])
            if basis is not None:
                return (u,)+basis
        return None
    return extend(7,candidates)


def directions(basis):
    return set(basis)|{opposite(u) for u in basis}


def word(row,basis):
    """Test whether all seven normalized coordinate magnitudes are 1/sqrt(7)."""
    q=dot(row,row)
    p=[dot(row,u) for u in basis]
    if any(7*t*t!=q*dot(u,u) for t,u in zip(p,basis)):
        return None
    return tuple(1 if t>0 else -1 for t in p)


def scaled(basis,reference):
    # A single exact sign supplies rational scales even when the input axes
    # have different lengths. Each projected component has the same norm.
    coeff=[Q(abs(dot(reference,u)),dot(u,u)) for u in basis]
    den=lcm(*(x.denominator for x in coeff))
    out=[tuple(t*int(a*den) for t in u) for a,u in zip(coeff,basis)]
    if not all(any(u) for u in out) or len({dot(u,u) for u in out})!=1:
        raise ArithmeticError('basis calibration')
    return out


def orient(signs,basis):
    u=[dot(signs,c) for c in zip(*basis)]
    g=gcd(*u)
    return tuple(x//g for x in u)


def repair(old,size,move):
    """Complete a rotated frame plus exact sign words, or return None on no match."""
    basis=find(old)
    if basis is None:
        return None
    frame=directions(basis)
    rest=[x for x in old if x not in frame]
    words=[word(x,basis) for x in rest]
    if not words or None in words:
        return None
    from cube import solve
    from build import axes
    canonical=list(map(tuple,axes(7)))
    answer,_,lost=solve(canonical+words,7,size,move)
    calibrated=scaled(basis,rest[0])
    target=frame|{orient(p,calibrated) for p in answer if all(p)}
    if len(target)!=size or len(set(old)-target)!=lost:
        raise ArithmeticError('transported completion')
    return [x for x in old if x in target]+sorted(target-set(old)),1,lost


def components(allowed):
    left=set(allowed)
    while left:
        group={left.pop()}
        todo=list(group)
        while todo:
            p=todo.pop()
            near={v for v in left if (v^p).bit_count()==2}
            group.update(near)
            left.difference_update(near)
            todo.extend(near)
        yield group


def needed(old,pinned,parity):
    """Necessary losses in one parity. Return None if the pins block every pattern."""
    from blockers import allowed
    from cube import sign
    universe={p for p in range(128) if p.bit_count()%2==parity}
    available=universe-pinned
    if len(available)<11:
        return None
    lower=[]
    for group in components(available):
        if len(group)>=10 and not allowed([sign(u,7) for u in group]):
            lower.append(max(0,10-len(group-old)))
    return max(11-len(universe-old),min(lower)) if lower else None


def exclusion(old,key,size,moves,pins):
    """Return a proof reason or None. A missing reason does not imply feasibility."""
    if key<=Q(9,49) and size>84:
        return 'The three-point bound at cosine 3/7 gives at most 84.'
    if key>Q('0.43478')**2:
        return None
    basis=find(old)
    if basis is None:
        return None
    frame=directions(basis)
    fixed={x for i,x in enumerate(old) if pins&(1<<i) or moves==0}
    if frame<=fixed:
        for s,cap in (('0.43060',78),('0.43183',79),('0.43478',86)):
            if key<=Q(s)**2 and size>cap:
                return f'All 14 axes fixed, capacity at most {cap} at cosine {s}.'
    if key>Q(9,49):
        return None
    rest=[u for u in old if u not in frame]
    if size>78:
        from cube import digit
        present=set()
        protected=set()
        for row in rest:
            p=word(row,basis)
            if p is not None:
                present.add(digit(p))
                if row in fixed:
                    protected.add(digit(p))
        costs=[needed(present,protected,k) for k in (0,1)]
        if None in costs:
            return ('Pinned signs prevent eleven vacancies including ten connected ones '
                    'containing a tetrahedron or five neighbours of an opposite-parity centre.')
        if 1+sum(costs)>moves:
            return (f'At least {1+sum(costs)} losses required by the frame and sign bounds '
                    f'(one signed axis and at least {sum(costs)} signs).')
        return None
    if frame<=fixed:
        if size>=73:
            # Each old non-axis vector with a zero coordinate must move.
            removable=[]
            for s in (-1,1):
                lost=set()
                for x in rest:
                    prod=1
                    for u in basis:
                        t=dot(x,u)
                        prod*=(t>0)-(t<0)
                    if prod!=s:
                        lost.add(x)
                if not lost&fixed:
                    removable.append(len(lost))
            if not removable or min(removable)>moves:
                return 'At least 59 non-axis points require one regular parity with all axes fixed.'
        from cube import digit,maximum
        retained={digit(p) for x in rest if x in fixed and (p:=word(x,basis)) is not None}
        selected,edges=maximum(7,retained)
        if len(selected)+14<size:
            return (f'With all axes and the required sign words fixed, a matching of '
                    f'{len(edges)} edges bounds the size by {14+len(selected)}.')
    return None
