#!/usr/bin/env python3
"""Exact replacement search for rational directions in any dimension >= 2.

Either find and verify a repair, rule out all real repairs within the edit
budget via a geometric bound or spherical cover, or return undecided.
An optional finite proposal pool can yield a witness but cannot exclude one.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from itertools import product
from math import gcd, isqrt, lcm
from pathlib import Path

from check import inspect, enclosure


def read(file, dimension=None):
    rows = []
    for s in Path(file).read_text(encoding='ascii').splitlines():
        a = [Q(t) for t in s.split(',')]
        if dimension is None:
            dimension = len(a)
        if len(a)!=dimension or dimension<2:
            raise ValueError('inconsistent or insufficient dimension')
        scale = lcm(*(t.denominator for t in a))
        v = [int(t*scale) for t in a]
        g = gcd(*v)
        if not g:
            raise ValueError('zero vector')
        rows.append(tuple(t//g for t in v))
    if not rows:
        raise ValueError('empty file')
    return rows


def norm(x):
    return sum(t*t for t in x)


def exceeds(u,v,a,b,key):
    """Positive scaling of each integer row is immaterial. a and b are squared norms."""
    p = sum(x*y for x,y in zip(u,v,strict=True))
    return p*abs(p)*key.denominator > key.numerator*a*b


def squared(s):
    return s*abs(s)


class Limited(Exception):
    pass


class Search:
    def __init__(self, file, size, moves, budget=5000000, pinned=()):
        self.old = read(file)
        self.n = len(self.old)
        self.d = len(self.old[0])
        self.target = size-self.n
        if self.target<=0 or moves<0 or moves>self.n or budget<1:
            raise ValueError('invalid target, movement limit or work budget')
        self.key = inspect(file,self.d,self.n)[0]
        self.lengths = list(map(norm,self.old))
        pinned = frozenset(pinned)
        if any(i<1 or i>self.n for i in pinned):
            raise ValueError('pinned indices are one-based input rows')
        self.pinned = sum(1<<(i-1) for i in pinned)
        self.moves = moves
        self.budget = budget
        self.used = 0
        self.trace = []
        self.certificate = None

    def spend(self,n=1):
        self.used += n
        if self.used>self.budget:
            raise Limited

    def conflicts(self,x,a,key):
        mask = 0
        for i,(y,b) in enumerate(zip(self.old,self.lengths)):
            self.spend()
            if exceeds(x,y,a,b,key):
                mask |= 1<<i
                if mask&self.pinned or mask.bit_count()>self.moves:
                    return None
        return mask

    def choose(self,candidates,pair_key):
        """Iterate compatible subsets, pruning on the union of forced deletions."""
        candidates.sort(key=lambda v:v[2].bit_count())
        def visit(chosen,used,available):
            need = self.target+used.bit_count()-len(chosen)
            for j,(x,a,mask) in enumerate(available):
                if len(available)-j<need:
                    break
                self.spend()
                total = used|mask
                if total.bit_count()>self.moves:
                    continue
                if len(chosen)+1>=self.target+total.bit_count():
                    return chosen+[x], total
                tail = []
                for k in range(j+1,len(available)):
                    y,b,cost = available[k]
                    self.spend()
                    if ((total|cost).bit_count()<=self.moves and
                            not exceeds(x,y,a,b,pair_key)):
                        tail.append((y,b,cost))
                if len(tail)>=self.target+total.bit_count()-len(chosen)-1:
                    answer = visit(chosen+[x],total,tail)
                    if answer is not None:
                        return answer
            return None
        return visit([],0,candidates)

    def proposed(self,points):
        exact = []
        for x in points:
            a = norm(x)
            mask = self.conflicts(x,a,self.key)
            if mask is not None:
                exact.append((x,a,mask))
        return self.choose(exact,self.key)

    def finish(self,witness):
        new,mask = witness
        kept = [u for i,u in enumerate(self.old) if not (mask>>i)&1]
        answer = kept+[tuple(t//gcd(*u) for t in u) for u in new]
        old_count = len(set(self.old)-set(answer))
        if any(self.pinned&(1<<i) and u not in answer for i,u in enumerate(self.old)):
            raise ArithmeticError('pinned direction lost')
        if len(answer)!=self.n+self.target or old_count>self.moves:
            raise ArithmeticError('replacement count')
        # Recheck all products with a fresh loop, including retained rows.
        lengths = list(map(norm,answer))
        for i,x in enumerate(answer):
            for j in range(i):
                if exceeds(x,answer[j],lengths[i],lengths[j],self.key):
                    raise ArithmeticError('invalid witness')
        return 'repaired',answer

    def children(self,cells):
        count = 1<<(self.d-1)
        if count*len(cells)>self.budget-self.used:
            raise Limited
        for axis,x in cells:
            for signs in product((-1,1),repeat=self.d-1):
                delta = signs[:axis]+(0,)+signs[axis:]
                yield axis,tuple(2*t+b for t,b in zip(x,delta))

    def solve(self,depth=8,pool=None):
        if depth<0:
            raise ValueError('negative depth')
        try:
            if self.d==7:
                import sys
                source=str(Path(__file__).resolve().parent/'src')
                if source not in sys.path:
                    sys.path.insert(0,source)
                from frames import exclusion
                self.certificate=exclusion(self.old,self.key,self.n+self.target,
                                           self.moves,self.pinned)
                if self.certificate:
                    return 'excluded',None
            if pool is not None:
                proposal = self.proposed(read(pool,self.d))
                if proposal:
                    return self.finish(proposal)
            cells = [(i,tuple(sign*int(j==i) for j in range(self.d)))
                     for i in range(self.d) for sign in (-1,1)]
            for h in range(depth+1):
                # Every point in the normalized cell has chord distance <= r
                # from the normalized centre. s is a rational upper bound.
                r = Q(1+isqrt((self.d-1)*10**24),10**12*(1<<h))
                s = enclosure(self.key,12+h)[1]
                old_key = squared(s+r)
                keep,broad = [],[]
                for axis,x in cells:
                    a = norm(x)
                    mask = self.conflicts(x,a,old_key)
                    if mask is not None:
                        keep.append((axis,x))
                        broad.append((x,a,mask))
                self.trace.append((h,len(keep)))
                if not keep:
                    return 'excluded',None
                if 4*r*r<2-2*s:
                    if self.choose(broad,squared(s+2*r)) is None:
                        return 'excluded',None
                proposal = self.proposed(x for _,x in keep)
                if proposal:
                    return self.finish(proposal)
                cells = self.children(keep)
        except (Limited,RecursionError):
            pass
        return 'undecided',None


def write(path,rows):
    with path.open('x',encoding='ascii') as f:
        for row in rows:
            f.write(','.join(map(str,row))+'\n')


if __name__=='__main__':
    cli = ArgumentParser(description=__doc__)
    cli.add_argument('input',type=Path)
    cli.add_argument('size',type=int)
    cli.add_argument('--moves',type=int,default=0)
    cli.add_argument('--out',type=Path)
    cli.add_argument('--pin',nargs='+',type=int,default=[],help='required one-based input rows')
    cli.add_argument('--pool',type=Path)
    cli.add_argument('--depth',type=int,default=8)
    cli.add_argument('--budget',type=int,default=5000000)
    a = cli.parse_args()
    try:
        search = Search(a.input,a.size,a.moves,a.budget,a.pin)
        result,rows = search.solve(a.depth,a.pool)
        if search.certificate:
            print(result,search.certificate)
        else:
            print(result,'levels and surviving cells',search.trace,'work units',search.used)
        if rows:
            missing = [i+1 for i,u in enumerate(search.old) if u not in set(rows)]
            print('omitted input rows (1-based)',missing)
            if a.out:
                write(a.out,rows)
            else:
                for row in rows:
                    print(','.join(map(str,row)))
    except (ValueError,ZeroDivisionError,OSError) as exc:
        cli.error(str(exc))
    raise SystemExit({'repaired':0,'excluded':1,'undecided':3}[result])
