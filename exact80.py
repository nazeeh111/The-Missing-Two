"""Standalone check of the public 78 or submitted 80 and 81 directions.
Read finite decimal digits and polarize squared distances. No project imports.
"""
from decimal import Decimal
from itertools import combinations
from math import isqrt
from pathlib import Path
from argparse import ArgumentParser


def check(file,size=80):
    limit={78:None,80:452543809122,81:452920537141}[size]
    rows=[list(map(Decimal,s.split(','))) for s in Path(file).read_text().splitlines()]
    if len(rows)!=size or any(len(u)!=7 or not all(x.is_finite() for x in u) for u in rows):
        raise ValueError(f'expected {size} rows of seven finite coordinates')
    k=max(0,max(-v.as_tuple().exponent for r in rows for v in r))
    def integer(v):
        sign,digits,exponent=v.as_tuple()
        return (-1)**sign*int(''.join(map(str,digits)))*10**(k+exponent)
    a=[[integer(x) for x in row] for row in rows]
    q=[sum(x*x for x in v) for v in a]
    if size==78:
        # Verify the two orbits without relying on the generator or row order.
        scale=10**k
        for v in a:
            nz=[x for x in v if x]
            if (len(nz) not in (1,7) or any(abs(x)!=scale for x in nz)
                    or (len(nz)==7 and sum(x<0 for x in v)%2)):
                raise ValueError('expected a signed axis or an even sign')
    elif any(10**14*abs(y-10**(2*k))>=10**(2*k) for y in q):
        raise ValueError('raw squared norm outside tolerance')
    best,divisor,pair,hits=0,1,None,0
    for i,j in combinations(range(size),2):
        num=q[i]+q[j]-sum((x-y)**2 for x,y in zip(a[i],a[j]))
        if num<=0:
            continue
        den=4*q[i]*q[j]
        if (num*num>=den or
                (limit is not None and num*num*10**24>=limit**2*den)):
            raise ValueError(f'upper bound or distinctness failed at {i+1}, {j+1}')
        if num*num*divisor>best*den:
            best,divisor,pair,hits=num*num,den,(i+1,j+1),1
        elif num*num*divisor==best*den:
            hits+=1
    if size==78:
        if 49*best!=9*divisor or hits!=672:
            raise ArithmeticError('expected cosine 3/7 and 672 contacts')
        print('64 even signs and 14 signed axes. Exact minimum angle arccos(3/7).')
    if not pair:
        raise ArithmeticError('missing positive pair')
    lo=isqrt(best*10**44//divisor)
    hi=lo+int(lo*lo*divisor<best*10**44)
    print(f'{size} distinct, {size*(size-1)//2} pairs, {hits} maximizing pairs. Exact normalization by row length.')
    print(f'0.{lo:022d} <= maximum cosine <= 0.{hi:022d}, witness {pair}')
    return lo,hi,pair


if __name__=='__main__':
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('file',type=Path,nargs='?')
    cli.add_argument('--size',type=int,choices=(78,80,81),default=80)
    args=cli.parse_args()
    name={78:'base7',80:'orbit7-80',81:'cells7-81'}[args.size]
    check(args.file or Path(__file__).parent/'data'/(name+'.csv'),args.size)
