"""Additional finite checks in the proof for ten missing signs in dimension seven.

A word is a seven-bit integer, least significant position first.
A family of words is represented by a bit set indexed by those integers.
"""
from itertools import combinations, permutations
from collections import Counter
import erasures as e


EVEN = tuple(x for x in range(128) if x.bit_count()%2==0)
BITS = tuple(1 << j for j in range(7))


def pack(words):
    return sum(1 << x for x in words)


def sign(x):
    return tuple(-1 if x & b else 1 for b in BITS)


def word(v):
    return sum(b for b,y in zip(BITS,v) if y<0)


def star(c):
    return pack(c ^ b for b in BITS)


STARS = {x:star(x) for x in range(128) if x.bit_count()%2}


def faces(fixed):
    out = set()
    for js in combinations(BITS,fixed):
        mask = sum(js)
        for v in {x & mask for x in EVEN}:
            out.add(pack(x for x in EVEN if x & mask == v))
    return sorted(out)


FACES, TETRA = faces(3), faces(4)
EIGHT = frozenset(x for x in EVEN if x < 16)
SEVEN = EIGHT - {0}
OUTSIDE = set(EVEN)-EIGHT
GROUP = tuple(a+b for a in permutations(range(4)) for b in permutations(range(4,7)))
SPECIAL = {(23,27,39),(23,39,75),(17,23,27),(23,27,29),(23,39,71)}


def classify(K):
    faces = [t for t in FACES if (K & t).bit_count() >= 7]
    stars = {x:(K & t).bit_count() for x,t in STARS.items() if (K & t).bit_count() >= 5}
    return faces, stars


def price(K, stars, face=0, budget=0):
    # One common-sum cap is available for each eligible star pair.
    five = [x for x,m in stars.items() if m==5]
    for x,y in combinations(five,2):
        if (K & STARS[x] & STARS[y]).bit_count() != 2:
            continue
        if all(bool(K & (1<<(x^b))) == bool(K & (1<<(y^b))) for b in BITS):
            budget += 2
    budget += sum({5:1,6:5,7:6}[m] for m in stars.values())
    return budget + sum(t & K == t and t & face != t for t in TETRA)


def two_stars():
    # Normalize an ordered pair of odd centres at distance d.
    a=1
    for d in (2,4,6):
        b=a^((1<<d)-1)
        for p in combinations(BITS,5):
            for q in combinations(BITS,5):
                # Equal and different positions can each be permuted freely.
                order = [(j in p,j in q) for j in BITS]
                if order != sorted(order[:d])+sorted(order[d:]):
                    continue
                union = {a^j for j in p}|{b^j for j in q}
                for others in combinations(set(EVEN)-union,10-len(union)):
                    yield pack(union.union(others))


def incidences():
    kinds = Counter()
    for K in set(two_stars()):
        f,s = classify(K)
        if f:
            continue
        kinds['pairs'] += 1
        if sorted(s.values()) == [6,6]:
            kinds['double'] += 1
        elif price(K,s)>10:
            raise ValueError(('pair',K,s))
    full=pack(EIGHT)
    for A in combinations(OUTSIDE,2):
        K=full|pack(A)
        f,s=classify(K)
        # A full face with a six-member star is checked separately.
        if f!=[full]:
            raise ValueError('full face')
        if 6 in s.values():
            if len(s)!=1:
                raise ValueError(s)
            kinds['full six'] += 1
        elif price(K,s,full,8)>10:
            if any((x>>4).bit_count()!=1 for x in A) or price(K,s,full,5)>10:
                raise ValueError(('full',A,s))
            kinds['full reduced'] += 1
        kinds['full'] += 1
    maps = [{x:sum(BITS[p[i]] for i,b in enumerate(BITS) if x&b) for x in OUTSIDE}
            for p in GROUP]
    reps=set()
    for A in combinations(sorted(OUTSIDE),3):
        K=pack(SEVEN)|pack(A)
        f,s=classify(K)
        if len(f)>1 or 7 in s.values() or (5 in s.values() and 6 in s.values()):
            B=min(tuple(sorted(row[x] for x in A)) for row in maps)
            reps.add(B)
            kinds['special'] += 1
        elif price(K,s,full,4)>10:
            raise ValueError(('puncture',A,s))
        kinds['puncture'] += 1
    if reps!=SPECIAL:
        raise ValueError(reps)
    expected={'pairs':4252, 'double':8, 'puncture':27720, 'special':160,
              'full':1540, 'full six':24, 'full reduced':72}
    if kinds!=expected:
        raise ArithmeticError(('incidence counts',kinds))
    print('Ten-word incidence enumeration:',dict(sorted(kinds.items())),flush=True)
    return kinds


def forms():
    """Recover all nonempty upper sets that can contain a candidate."""
    for name,m in e.ideals(10):
        if len(m)<4 or name=='47':
            continue
        v=e.cut(e.vertices(m),(72,)*7+(-161,),1<<81)
        yield name,(frozenset(word(e.SIGNS[i]) for i in m),v)


ROWS=dict(forms())
U=(1,1,1,1,1,1,-1)
W=(1,1,1,1,1,-1,1)
J=(3,3,1,1,1,-1,1)
F=(3,3,1,1,1,1,-1)
T=(1,1,1,1,0,0,0)
EX=(2,1,1,1,0,0,0)


def captests(v,cs):
    for j,(f,r) in enumerate(cs):
        v=e.cap_cut(v,f,r,j)
    return v


def lift(indices,numerator=51,denominator=100):
    # Represent A - (numerator/denominator) D >= 3.
    # The arguments are signed indices in descending order of their values.
    coeff=[0]*7
    for i,w in zip(indices,(denominator-numerator,denominator,denominator+numerator)):
        coeff[abs(i)-1]=w if i>0 else -w
    return tuple(coeff)


def possible(v,ls):
    for j,f in enumerate(ls):
        v=e.cut(v,e.column(f)+(-300,),1<<(82+j))
        if not any(e.long_points(v)):
            return {}
    return v


def failures(v,ls=()):
    for r,y in e.long_points(v):
        if e.dot(y,y)==7*r[-1]**2 and any(e.dot(y,f)==300*r[-1] for f in ls):
            continue
        yield r,y


def extra_tests():
    if len(ROWS)!=27:
        raise ValueError('unexpected upper sets')
    for k,tests in [('36',[(U,6),(J,1)]),('36',[(W,6),(F,1)]),
                    ('36.27',[(T,1),(U,6),(J,1)]),('36.17',[(U,6)]),
                    ('4567.36',[(F,1)])]:
        if any(failures(captests(ROWS[k][1],tests))):
            raise ValueError(k)
    # Row 46 on the triple 234. When the previous test failed,
    # the width bound applies to every point of squared length seven left.
    v=ROWS['46'][1]
    for j,(s,t,p,q) in enumerate([(3,5,0,0),(1,3,1,1),(1,4,3,4),(11,50,2,3)]):
        if q:
            g=(0,-q,0,q,0,0,0)
            if any(e.long_points(e.cut(v,e.column(g)+(p,),1<<89))):
                raise ValueError('width',s,t)
        f=lift((2,3,4),s,t)
        v=e.cut(v,e.column(f)+(-3*t,),1<<(84+j))
    for r,y in e.long_points(v):
        if y!=tuple(x*r[-1] for x in EX):
            raise ValueError('lift',r,y)


def transform(f,p,z):
    return tuple(f[i]*z[i] for i in p)


def configurations(K,fs,cs):
    # From a chamber to K, the all-positive word maps to u. Bits 7
    # with 6 and 7 with 5 must map to two available neighbours.
    options={}
    for u in sorted(K):
        S={u^w for w in K}
        z=sign(u)
        for a,b,c in permutations(range(7),3):
            if (BITS[a]+BITS[b]) not in S or (BITS[a]+BITS[c]) not in S:
                continue
            for d in permutations(set(range(7))-{a,b,c}):
                p=(*d,c,b,a)
                Z=frozenset(sum(BITS[j] for j,i in enumerate(p) if w&BITS[i]) for w in S)
                matches=[k for k,(D,_) in ROWS.items() if D<=Z]
                if not matches:
                    continue
                projections=[]
                for f in fs:
                    row=transform(f,p,z)
                    entries=[(i+1)*x for i,x in enumerate(row) if x]
                    projections.append(lift(sorted(entries,key=lambda i:i if i>0 else 14+i)))
                ls=tuple(sorted(projections,key=e.column))
                caps=tuple((transform(f,p,z),r) for f,r in cs)
                if len(cs)==2 and cs[0][1]==cs[1][1]:
                    caps=tuple(sorted(caps,key=lambda a:e.column(a[0])))
                for k in matches:
                    options.setdefault((k,ls,caps),set()).add(Z)
    return options


def check_tail(masks):
    # All missing signs matching the exceptional axis have only zero
    # or two minus symbols. Only word 66 may reverse position 2.
    for Z in masks:
        match={x for x in Z if not x&1}
        if (any(x.bit_count()>2 for x in match) or
                any(x&2 and x!=66 for x in match)):
            raise ValueError('axis tail',Z)


def verify_cover(kind,K,fs,cs):
    opts=configurations(K,fs,cs)
    count=Counter()
    for (k,ls,caps),masks in opts.items():
        # In this one case use the refined lift checked in extra_tests.
        if k=='46' and lift((2,3,4)) in ls:
            count['lift']+=1
            continue
        v=captests(possible(ROWS[k][1],ls),caps)
        bad=list(failures(v,ls))
        if not bad:
            continue
        if kind in ('same','different'):
            if all(y==tuple(x*r[-1] for x in EX) for r,y in bad):
                if max(e.dot(f,EX) for f,m in caps)<11:
                    raise ValueError('weak cover')
                count['weak']+=1
                continue
            if k!='36' or {f for f,_ in caps}!={(2,3,2,2,2,2,-2),(2,3,2,2,2,-2,2)}:
                raise ValueError((kind,k,caps,bad[:1]))
        elif not (kind==(23,39,71) and k=='56.27' and ls==(lift((2,3,4)),) and caps==((U,6),)):
            raise ValueError((kind,k,ls,caps,bad[:1]))
        test=e.cut(v,(1,)*7+(-2,),1<<92)
        for r,y in failures(test,ls):
            if y!=tuple(x*r[-1] for x in EX):
                raise ValueError(('axis',kind,k,r,y))
        check_tail(masks)
        count['axis']+=1
    print('Cover',kind,len(opts),dict(sorted(count.items())),flush=True)
    return (len(opts),count['lift'],count['weak'],count['axis'])


def run():
    incidences()
    extra_tests()
    common=((-1,0,0,0,0,1,1),(0,0,0,0,1,1,1))
    data=[
        ((23,27,39),common[1:], [((-2,-2,-2,2,2,2,3),5),((-10,-10,3,-3,3,16,16),1)]),
        ((23,39,75),common[1:], [((-2,-2,-2,2,2,2,3),5),((-1,-1,1,-1,3,3,1),1)]),
        ((17,23,27),common,[((0,0,0,0,0,1,1),2)]),
        ((23,27,29),common,[((0,0,0,0,0,1,1),2)]),
        ((23,39,71),common[1:], [((-1,-1,-1,1,1,1,1),6)])]
    counts=[verify_cover(A,SEVEN|set(A),fs,cs) for A,fs,cs in data]
    counts.append(verify_cover('full',ROWS['4567.27'][0],((1,1,1,0,0,0,0),),
                               [((3,2,2,2,2,2,-2),5)]))
    for j in (1,2):
        K=({32^b for b in BITS if b!=1}|{64^b for b in BITS if b!=j})
        f=(3,2,2,2,2,-2,2)
        g=tuple(a*(3 if b==j else 2) for a,b in zip(U,BITS))
        if sum(t & pack(K)==t for t in TETRA)>4:
            raise ArithmeticError('tetrahedra in the double star')
        counts.append(verify_cover('same' if j==1 else 'different',K,(),[(f,5),(g,5)]))
    if counts!=[(2434,4,0,0),(1076,0,0,0),(171,2,0,0),(172,2,0,0),
                (175,0,0,1),(261,0,0,0),(97,0,30,1),(321,0,57,0)]:
        raise ArithmeticError(('unexpected cover counts',counts))


if __name__=='__main__':
    run()
