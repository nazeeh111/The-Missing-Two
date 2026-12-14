"""Recognize a 48-sign subcode and compute the minimum loss to restore 78.

Integer rays are oriented, primitive, distinct and seven-dimensional.
The 48 defining signs are fixed. Other points may have arbitrary directions.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, isqrt

from blockers import SIGNS, AXES, dot, label, allowed
from build import write
from frames import opposite, scaled, orient, word

PARITIES=(SIGNS,tuple(map(opposite,SIGNS)))
STANDARD=AXES[1::2]


def require(test,why):
    if not test:
        raise ArithmeticError(why)


def primitive(x):
    g=gcd(*x)
    if not g:
        raise ValueError('zero direction')
    return tuple(v//g for v in x)


def ray(x):
    p=primitive(x)
    return max(p,opposite(p))


def in_face(missing):
    """Vacant words share two or more prescribed coordinate signs."""
    return sum(len({p[i] for p in missing})<=1 for i in range(7))>=2


def family(rows):
    have=set(rows)
    for signs in PARITIES:
        missing=set(signs)-have
        if len(missing)<=16 and in_face(missing):
            return signs
    return None


def possible_axes(rows,minimum=8,visible=48):
    # Every pair at 3/7 gives the difference of two unit vectors, up to
    # a common scale. Require repeated differences before taking bisectors.
    norms=[dot(x,x) for x in rows]
    freq=Counter()
    for i,u in enumerate(rows):
        for j,v in enumerate(rows[:i]):
            p=dot(u,v)
            if p>0 and 49*p*p==9*norms[i]*norms[j]:
                freq[ray([7*p*x-3*norms[i]*y for x,y in zip(u,v)])]+=1
    roots=[z for z in freq if freq[z]>=minimum]
    seen=set()
    for u,v in combinations(roots,2):
        if dot(u,v):
            continue
        a,b=dot(u,u),dot(v,v)
        k=isqrt(a*b)
        if k*k!=a*b:
            continue
        for s in (-1,1):
            w=ray([b*x+s*k*y for x,y in zip(u,v)])
            if w in seen:
                continue
            seen.add(w)
            q=dot(w,w)
            if sum(7*dot(w,x)**2==q*p for x,p in zip(rows,norms))>=visible:
                yield w


def recognize(rows):
    """Return a common-length integral frame and the sign orbit, or None."""
    if len(rows)<48:
        return None
    direct=family(rows)
    if direct is not None:
        return STANDARD,direct
    def extend(basis,candidates):
        if len(basis)==7:
            labelled=[(x,p) for x in rows if (p:=word(x,basis)) is not None]
            signs=family(p for x,p in labelled)
            if signs is not None:
                return scaled(basis,labelled[0][0]),signs
            return None
        for i,v in enumerate(candidates):
            if len(basis)+len(candidates)-i<7:
                break
            found=extend(basis+(v,),[u for u in candidates[i+1:] if not dot(u,v)])
            if found is not None:
                return found
        return None
    return extend((),sorted(possible_axes(rows),reverse=True))


def project(row,basis):
    return primitive([dot(row,u) for u in basis])


def conflict(u,v):
    p=dot(u,v)
    return p>0 and 49*p*p>9*dot(u,u)*dot(v,v)


def blockers(rows,signs):
    missing=set(signs)-set(rows)
    return {u for u in rows if u not in signs and any(conflict(u,v) for v in missing)}


def obstruction(old,fixed,size,moves):
    """Use a face only if a full set of 48 defining signs is pinned."""
    if size<78:
        return None
    found=recognize(list(fixed))
    if found is None:
        return None
    if size>78:
        return 'Pinned signs include 48 outside one face, giving capacity 78.'
    basis,signs=found
    local=[project(p,basis) for p in old]
    bad=blockers(local,signs)
    if bad&{project(p,basis) for p in fixed}:
        return 'A fixed direction conflicts with a sign forced at size 78.'
    if len(bad)>moves:
        return f'All signs forced at size 78, requiring {len(bad)} changes.'
    return None


def solve(old,size,move):
    """Exact cost at 78. For smaller targets also try direct sign/axis insertion."""
    found=recognize(old)
    if found is None:
        return None
    basis,signs=found
    local=[project(p,basis) for p in old]
    keep=set(local)
    if len(keep)!=len(old) or size<=len(old):
        raise ValueError('need distinct input rays and a larger target')
    if any(conflict(u,v) for u,v in combinations(local,2)):
        raise ValueError('input violates 3/7')
    missing=set(signs)-keep
    if size>78:
        raise ValueError('capacity 78 with the 48 defining signs fixed')
    if size<78 and allowed(missing):
        from blockers import solve as small
        # The smaller-vacancy result gives the exact cost at all targets.
        even=signs==SIGNS
        result,cost=small(local if even else list(map(opposite,local)),size)
        answer=result if even else list(map(opposite,result))
    else:
        vacant=[p for p in signs+AXES if p not in keep]
        free=[p for p in vacant if all(not conflict(p,u) for u in local)]
        if len(old)+len(free)>=size:
            answer=local+free[:size-len(old)]
            cost=0
        elif size<78:
            raise ValueError('smaller target outside direct sign/axis completion, undecided')
        else:
            bad=blockers(local,signs)
            good=[x for x in local if x not in bad]
            occupied={label(x) for x in good if x not in signs}
            answer=good+[p for p in signs if p not in keep]+[p for p in AXES if p not in occupied]
            cost=len(bad)
    if cost and not move:
        raise ValueError(f'{cost} changes required with defining signs fixed, try --move-neighbors')
    out=[orient(p,basis) for p in answer]
    require(len(set(out))==len(out)==size and len(set(old)-set(out))==cost,'repair cost')
    require(not any(conflict(u,v) for u,v in combinations(out,2)),'repair angle')
    return out,1,cost


def example(L):
    L=Q(L)
    if L<30:
        raise ValueError('expected L >= 30')
    return [p for p in SIGNS if p[:2]!=(1,1)]+[(L.numerator,)+(L.denominator,)*6]


def examples():
    old=example(44)
    safe=example(45)
    return {'face7-49':old,'face7-77':solve(old,77,False)[0],
            'face7-safe49':safe,'face7-78':solve(safe,78,False)[0]}


def audit():
    # Check the chord, lower envelope and four-vertex calculations with rationals.
    h=Q(8,5)
    ends=((h,Q(11,5)),(Q(12,5),Q(13,10)))
    for t,s in ends:
        require(s*s<5-4*(t-Q(3,2))**2,'tail height')
        for r,w in ends:
            require(3*(t+r-3)+s*w/2>3,'shared axis')
    def lower(d):
        cap=3-d
        z2=cap**2 if cap<=h else max(h*h+(cap-h)**2,5*cap*cap/9)
        return 14-2*z2-d*d
    for d in (h,Q(3)):
        require((25*lower(d)-340-9*d*d)**2<36*d*d*340 and 340>9*d*d,
                'two tilted caps')
    points=[(Q(0),Q(2)),(Q(6,5),Q('2.70')),(Q(7,5),Q('2.63')),(h,Q('2.74'))]
    require(lower(Q(3,5))>=Q('2.35')**2,'middle breakpoint')
    bounds=[[200,83,104,83],[29,112,115],[204,231],[268]]
    for i,(d,s) in enumerate(points):
        require(lower(d)>=s*s and s>=2+2*d/5,'lower polygon')
        for j,(r,t) in enumerate(points[i:],i):
            if i:
                require(s*t+d*r>=Q('8.73'),'same type')
            W=(14-s*s-d*d)*(14-t*t-r*r)
            u=Q(bounds[i][j-i],1000)
            test=max(0,6-s*t+d*r)**2
            require(W>0 and (test==W*u*u if i==j==0 else test<W*u*u),'vertex pair')
    require(Q(7,100)*Q(87,100)**2<Q(53,1000),'exceptional product')
    require(8*Q(53,1000)<min(Q(16*17,125),Q(3,7)+Q(3,25)),'sum')
    require(2*Q(53,1000)-Q(8,100)*Q(526,100)**2/15<0,'exceptional row')
    for u in (Q(-1),Q(0),Q(1,2),Q(1)):
        p2=(5*u*u-1)/4
        p3=(7*u**3-3*u)/4
        f=(u-Q(1,5))*(u+Q(3,5))**2
        require(f==Q(16,125)+(Q(3,7)+Q(3,25))*u+Q(4,5)*p2+Q(4,7)*p3,'expansion')
    print('48 fixed signs, 14 labels, 16 forced sign words at equality. Vertex checks passed.')


if __name__=='__main__':
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('--write',action='store_true',help='regenerate the four example files')
    args=cli.parse_args()
    audit()
    if args.write:
        for name,pts in examples().items():
            write(name,pts)
