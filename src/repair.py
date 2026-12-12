#!/usr/bin/env python3
"""Exact completion for parity codes and two specified templates. All inputs are rational directions.
Leave the first N rows fixed whenever a direct completion exists in the family.
"""
from argparse import ArgumentParser
from fractions import Fraction
from math import gcd, lcm
from pathlib import Path

from blocks import core
from build import axes, hemicube
from curve import replacements, capacity, LABELS


def vector(line):
    vals=[Fraction(x) for x in line.split(',')]
    m=lcm(*(z.denominator for z in vals))
    z=[int(x*m) for x in vals]
    g=gcd(*z)
    if not g:
        raise ValueError("zero direction")
    return tuple(x//g for x in z)


def parse(source):
    old=[vector(line) for line in Path(source).read_text().splitlines()]
    if len(old)<2 or len(set(old))!=len(old):
        raise ValueError("need at least two distinct directions and no duplicates")
    d=len(old[0])
    if d not in (5,6,7,8,16) or any(len(x)!=d for x in old):
        raise ValueError("expected dimension 5, 6, 7, 8 or 16")
    return old,d


def show(rows):
    return ''.join(','.join(map(str,row))+'\n' for row in rows)


def target_is_active(old, d):
    # Pairs of signs at Hamming distance two attain the sign threshold.
    if d==6:
        return any(sum(t!=0 for t in u)==1 and x[i]*u[i]==1
                   for i in range(6) for u in old for x in old if all(x))
    signs=[v for v in old if sum(t!=0 for t in v)==7 or (d==8 and all(v))]
    return any(sum(a*b for a,b in zip(x,y))==(4 if d==8 else 3)
               for j,x in enumerate(signs) for y in signs[:j])


def complete(old,d,n,mode='direct'):
    if d not in (5,6,7,8,16) or any(len(u)!=d or not any(u) for u in old):
        raise ValueError('unsupported dimension or zero direction')
    if len(old)<2 or len(set(old))!=len(old):
        raise ValueError('need at least two distinct directions and no duplicates')
    if n<=len(old):
        raise ValueError("target must be larger than the input")
    H=list(map(tuple,core() if d==16 else hemicube(d)))
    A=list(map(tuple,axes(d)))
    keep=set(old)
    if d in (5,6,7) and set(A)<=keep and all(
            all(abs(v)==1 for v in x) or (d==7 and len(old)==72 and 0 in x)
            for x in keep-set(A)):
        from cube import solve as solve_cube
        return solve_cube(old,d,n,mode!='direct')
    if d==5:
        raise ValueError('dimension five requires all signed axes and sign rows')
    if d==7 and not set(A)<=keep:
        from frames import repair as frame_repair
        transported=frame_repair(old,n,mode!='direct')
        if transported is not None:
            return transported
    if d==7 and len(old)>=48 and (n>78 or not keep<=set(H+A)):
        from face16 import solve as face_solve
        result=face_solve(old,n,mode!='direct')
        if result is not None:
            return result
    if d==7 and not keep<=set(H+A):
        # Use only the supplied 32-place representatives for this path.
        # Taking a subset can improve the angle, so also require an active pair.
        import sys
        root=Path(__file__).resolve().parents[1]
        sys.path.insert(0,str(root))
        from check import inspect
        for size,filename in ((80,'orbit7-80.csv'),(81,'cells7-81.csv')):
            if n>size:
                continue
            source=root/'data'/filename
            tokens=source.read_text().splitlines()
            directions=[vector(v) for v in tokens]
            if not keep<=set(directions):
                continue
            key=inspect(source,7,size)[0]
            norms=[sum(v*v for v in row) for row in old]
            if not any((p:=sum(a*b for a,b in zip(u,v)))>0 and
                       p*p*key.denominator==key.numerator*norms[i]*norms[j]
                       for i,u in enumerate(old) for j,v in enumerate(old[:i])):
                raise ValueError('input has a stricter angle than this completion')
            order=old+[u for u in directions if u not in keep][:n-len(old)]
            return [tokens[directions.index(row)].split(',') for row in order],1,0
    if d==7 and (not keep<=set(H+A) or (n>78 and not set(H)<=keep)):
        from blockers import solve
        rows,moved=solve(old,n)
        if moved and mode=='direct':
            raise ValueError(f'{moved} changes required with retained signs fixed; try --move-neighbors')
        return rows,1,moved
    if not keep<=set(H+A):
        raise ValueError("outside these families; try edits.py for general inputs")
    if not target_is_active(old,d):
        raise ValueError("input separates more strongly than the family threshold")
    if n<=len(H)+len(A):
        missing=[v for v in H+A if v not in keep]
        return old+missing[:n-len(old)],1,0
    if not set(H)<=keep:
        raise ValueError("beyond the standard completion with an incomplete sign set; undecided")
    if d!=8:
        raise ValueError(f"impossible while retaining the sign core at its family bound "
                         f"(capacity {len(H)+len(A)}); other changes undecided")
    vacant=[u for u,v in zip(LABELS,A) if v not in keep]
    if n>240:
        raise ValueError("impossible with all 128 signs retained (capacity 240)")
    allowed=0 if mode=='direct' else len(A)-len(vacant)
    # Fewer vacant opposite pairs never reduce the capacity. Try to avoid them
    # by considering both signs afresh at each step.
    labels=list(vacant)
    for moved in range(allowed+1):
        base=[v for v in old if v not in {A[LABELS.index(u)] for u in labels}]
        if len(base)+capacity(labels)>=n:
            new=replacements(labels)
            D=3 if capacity(labels)==2*len(labels) else 1
            return base+new[:n-len(base)],D,moved
        choices=[u for u in LABELS if u not in labels]
        if choices:
            labels.append(min(choices,key=lambda u:-u in labels))
    raise ValueError(f"direct capacity {len(old)+capacity(vacant)}; try --move-axes")


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('size',type=int)
    p.add_argument('output',type=Path)
    p.add_argument('--move-axes','--move-neighbors',action='store_true')
    args=p.parse_args()
    try:
        old,d=parse(args.input)
        rows,D,moved=complete(old,d,args.size,'axes' if args.move_axes else 'direct')
        with args.output.open('x',encoding='ascii') as out:
            out.write(show(rows))
    except (ValueError, OSError) as exc:
        p.error(str(exc))
    print(f'{len(rows)} directions, {moved} old points replaced, D={D}. '
          'Normalize each row. Tokens a:b denote a+b*sqrt(D).')


if __name__=='__main__':
    main()
