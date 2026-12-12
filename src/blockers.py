"""Compute a minimum replacement set when surviving sign vectors stay fixed."""
from itertools import combinations

from build import axes, hemicube, write

SIGNS = tuple(map(tuple,hemicube(7)))
AXES = tuple(map(tuple,axes(7)))


def allowed(missing):
    # Forbid a tetrahedron and five members of an odd star.
    for fixed in combinations(range(7),4):
        counts = {}
        for p in missing:
            key = tuple(p[j] for j in fixed)
            counts[key] = counts.get(key,0)+1
            if counts[key]==4:
                return False
    stars = {}
    for p in missing:
        for j in range(7):
            q = p[:j]+(-p[j],)+p[j+1:]
            stars[q] = stars.get(q,0)+1
            if stars[q]>=5:
                return False
    return True


def dot(u,v):
    return sum(x*y for x,y in zip(u,v,strict=True))


def label(x):
    i = max(range(7),key=lambda j:abs(x[j]))
    if 112*x[i]*x[i]<=81*dot(x,x):
        raise ArithmeticError('missing strict axis label')
    return AXES[2*i+int(x[i]>0)]


def solve(old,size):
    """Input consists of distinct oriented primitive integer rays in dimension 7."""
    keep = set(old)
    if len(keep)!=len(old) or size<=len(keep) or any(len(x)!=7 or not any(x) for x in old):
        raise ValueError('input shape, count or duplicates')
    missing = [p for p in SIGNS if p not in keep]
    if not allowed(missing):
        raise ValueError('vacancies outside the proved family; undecided, try edits.py')
    extra = [x for x in old if x not in SIGNS]
    active = False
    for i,x in enumerate(old):
        for y in old[:i]:
            v = dot(x,y)
            if v>0:
                diff = 49*v*v-9*dot(x,x)*dot(y,y)
                if diff>0:
                    raise ValueError('input does not respect 3/7')
                active |= diff==0
    if not active:
        raise ValueError('input separates more strongly than 3/7')
    if size>78:
        raise ValueError('capacity 78 if the surviving signs stay fixed')
    labels = [label(u) for u in extra]
    if len(set(labels))!=len(labels) or len(labels)>14:
        raise ArithmeticError('label collision')
    need = max(0,size-len(old)-(14-len(extra)))
    def hits(p,x):
        v = dot(p,x)
        return v>0 and 7*v*v>9*dot(x,x)
    blocked = [sum(1<<i for i,x in enumerate(extra) if hits(p,x)) for p in missing]
    # Enumerate at most 2^14 sets of displaced old points, in cardinality order.
    for k in range(len(extra)+1):
        for deleted in combinations(range(len(extra)),k):
            mask = sum(1<<i for i in deleted)
            restore = [p for p,b in zip(missing,blocked) if b&~mask==0][:need]
            if len(restore)<need:
                continue
            lost = {extra[i] for i in deleted}
            live = {labels[i] for i in range(len(extra)) if i not in deleted}
            available = [v for v in AXES if v not in live]
            base = [v for v in old if v not in lost]+restore
            out = base+available[:size-len(base)]
            if len(out)!=size or len(keep-set(out))!=k:
                raise ArithmeticError('completion count')
            return out,k
    raise ArithmeticError('missing completion')


def example():
    p = (1,)*7
    q = (-1,)*6+(1,)
    def tilt(u):
        k = next(j for j,x in enumerate(u) if x)
        if k>1:
            return u
        v = list(p if u[k]>0 else q)
        v[k] *= 13
        return tuple(v)
    return [v for v in SIGNS if v!=p and v!=q]+[tilt(u) for u in AXES]


if __name__=='__main__':
    old = example()
    write('blocked7-76',old)
    for n in (77,78):
        repaired,moved = solve(old,n)
        print(n,'points with',moved,'displaced directions')
        write(f'repair7-{n}',repaired)
