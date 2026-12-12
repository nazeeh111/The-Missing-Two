"""Exact sign completions with the entire signed coordinate frame retained."""
from itertools import combinations

from build import axes, write
from orthants import expansion


def sign(word,d):
    return tuple(-1 if (word>>i)&1 else 1 for i in range(d))


def digit(row):
    return sum((x<0)<<i for i,x in enumerate(row))


def neighbours(word,d):
    return [word^(1<<i) for i in range(d)]


def residual(d,S):
    if not S<=set(range(1<<d)):
        raise ValueError('sign word out of range')
    blocked={u for p in S for u in neighbours(p,d)}
    if S&blocked:
        raise ValueError('one-bit neighbours violate the required angle')
    return set(range(1<<d))-S-blocked


def certify(d,S,chosen,edges):
    """A matching gives an upper bound, an equally large completion attains it."""
    free=residual(d,S)
    if not S<=chosen or not chosen-S<=free:
        raise ArithmeticError('missing or forbidden vertex')
    if any(p^(1<<j) in chosen for p in chosen for j in range(d)):
        raise ArithmeticError('adjacent labels')
    ends=[v for e in edges for v in e]
    if (len(set(ends))!=2*len(edges) or not set(ends)<=free or
            any((u^v).bit_count()!=1 for u,v in edges)):
        raise ArithmeticError('invalid matching')
    if len(chosen)!=len(S)+len(free)-len(edges):
        raise ArithmeticError('mismatched upper and lower bounds')


def maximum(d,S):
    """Return a largest independent superset of S and a matching certificate."""
    S=frozenset(S)
    free=residual(d,S)
    left=sorted(u for u in free if u.bit_count()%2==0)
    adj={u:[v for v in neighbours(u,d) if v in free] for u in left}
    mate={}
    def augment(u,visited):
        for v in adj[u]:
            if v in visited:
                continue
            visited.add(v)
            if v not in mate or augment(mate[v],visited):
                mate[v]=u
                return True
        return False
    for u in left:
        augment(u,set())
    # Follow alternating paths starting at free even vertices.
    even=set(left)-set(mate.values())
    odd=set()
    todo=sorted(even)
    while todo:
        for v in adj[todo.pop()]:
            if v in odd:
                continue
            odd.add(v)
            if v not in mate:
                raise ArithmeticError('augmenting path remains')
            if mate[v] not in even:
                even.add(mate[v])
                todo.append(mate[v])
    chosen=S | even | (free-set(left)-odd)
    edges=tuple(sorted((u,v) for v,u in mate.items()))
    certify(d,S,chosen,edges)
    return chosen,edges


def lower_cost(d,S,m,capacity):
    # A removed word can pay for at most d neighbours minus itself.
    loss=max(0,(m-capacity+d-2)//(d-1))
    # On deleting the last bit, the neighbours of one parity form a closed
    # one-step neighbourhood in d-1 bits. Check all potential parity counts.
    e=sum(u.bit_count()%2==0 for u in S)
    k=1<<(d-1)
    g=expansion(d-1)
    penalty=min(max(0,e-i)+max(0,len(S)-e-(m-i))
                for i in range(m+1) if g[i]+m-i<=k and g[m-i]+i<=k)
    return max(loss,penalty)


def repair_words(d,S,m,move):
    """Find a least-change solution at target m. The signed axes are pinned."""
    S=frozenset(S)
    if not 5<=d<=7 or m<=len(S):
        raise ValueError('expected a larger target in dimension five, six or seven')
    full,matching=maximum(d,S)
    if m>1<<(d-1):
        raise ValueError(f'capacity {2*d+(1<<(d-1))} with all signed axes retained')
    if m<=len(full):
        return S|set(sorted(full-S)[:m-len(S)]),0
    if not move:
        raise ValueError(f'direct capacity {len(full)+2*d} with a matching of '
                         f'{len(matching)} edges; try --move-neighbors')
    even={x for x in S if x.bit_count()%2==0}
    minority=min((even,S-even),key=len)
    preferred=sorted(minority)+sorted(S-minority)
    # Every target can be met by discarding the minority parity. For a
    # cheaper solution enumerate losses, trying that parity first.
    for k in range(lower_cost(d,S,m,len(full)),len(minority)):
        for group in combinations(preferred,k):
            fixed=S-set(group)
            chosen,_=maximum(d,fixed)
            if len(chosen)>=m:
                restored=fixed|set(sorted(chosen-fixed)[:m-len(fixed)])
                if len(S-restored)!=k:
                    raise ArithmeticError('a smaller repair should have been found')
                return restored,k
    remaining=S-minority
    parity=next(iter(remaining)).bit_count()%2
    more=[p for p in range(1<<d) if p.bit_count()%2==parity and p not in S]
    return remaining|set(more[:m-len(remaining)]),len(minority)


def solve(old,d,n,move):
    frame=set(map(tuple,axes(d)))
    other=set(old)-frame
    if len(old)!=len(set(old)) or not frame<=set(old):
        raise ValueError('expected distinct directions including every signed axis')
    if any(len(v)!=d or not any(v) for v in old):
        raise ValueError('wrong dimension or zero direction')
    if not other:
        raise ValueError('input separates more strongly than the family threshold')
    zero=[x for x in other if 0 in x]
    regular=other-set(zero)
    if any(abs(v)!=1 for x in regular for v in x):
        raise ValueError('outside the sign family; try edits.py')
    S={digit(x) for x in regular}
    if d==7 and not any((p^q).bit_count()==2 for p,q in combinations(S,2)):
        raise ValueError('input separates more strongly than the family threshold or lacks a sign contact')
    if zero:
        # Sharp boundary case. A zero coordinate is impossible in a target
        # with at least 59 non-axis points. At size 72 this costs one change.
        if d!=7 or len(zero)!=1 or len(S)!=57 or n<=72:
            raise ValueError('outside the single-zero boundary case; try edits.py')
        for i,x in enumerate(old):
            for y in old[:i]:
                p=sum(a*b for a,b in zip(x,y))
                if p>0 and 49*p*p>9*sum(v*v for v in x)*sum(v*v for v in y):
                    raise ValueError('input violates the cosine bound 3/7')
        if n<=78 and not move:
            raise ValueError('direct capacity 72 at a zero coordinate; try --move-neighbors')
    chosen,cost=repair_words(d,S,n-2*d,move)
    target=frame|{sign(u,d) for u in chosen}
    result=[x for x in old if x in target]+sorted(target-set(old))
    if len(result)!=n or len(set(old)-target)!=cost+len(zero):
        raise ArithmeticError('movement count')
    return result,1,cost+len(zero)


def sparse(d,centres):
    reserved={v for p in centres for v in neighbours(p,d)}
    return set(centres)|{x for x in range(1<<d) if x.bit_count()%2==0 and x not in reserved}


def rows(S,d=7):
    return list(map(tuple,axes(d)))+[sign(x,d) for x in sorted(S)]


def examples():
    start=rows([1,2,12,20])
    first,_,t=solve(start,7,68,False)
    centre=[1^sum(((j&i).bit_count()%2)<<(i-1) for i in range(1,8)) for j in range(8)]
    if any((u^v).bit_count()!=4 for u,v in combinations(centre,2)):
        raise ArithmeticError('simplex centres')
    if any(x.bit_count()%2!=1 for x in centre):
        raise ArithmeticError('centre parity')
    if t or len(maximum(7,{1,2,12,20})[1])!=50:
        raise ArithmeticError('matching example')
    seed=rows(sparse(7,centre[:7]))
    middle,_,cost=solve(seed,7,61,True)
    if cost!=5:
        raise ArithmeticError('five movements')
    boundary=rows(sparse(7,[1])-{1})+[(0,1,1,1,1,1,1)]
    repaired,_,k=solve(boundary,7,78,True)
    if k!=1 or set(repaired)!=set(rows(sparse(7,[]))):
        raise ArithmeticError('boundary example')
    return {'cube7-18':start,'cube7-68':first,'stars7-36':seed,
            'stars7-61':middle,'zero7-72':boundary}


if __name__=='__main__':
    for name,points in examples().items():
        write(name,points)
        print(name,len(points),'directions')
