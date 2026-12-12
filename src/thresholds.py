"""Strict unrestricted lower bounds on the best cosines at sizes 80 and 81."""
from argparse import ArgumentParser
from fractions import Fraction as Q
import threepoint as t
import gridcheck
from degrees import angle, decimal

CASES={
    80:(Q(419,1000),[0,0,2,36,382,777,883,897,717,392,253,8],
        '65.228530601699762'),
    81:(Q(263,625),[0,0,2,33,415,752,778,722,439,338,126],
        '65.114894862317389')
}


def scale(poly,L,d):
    """L=b/c. Return c^d P(bu/c,bv/c,bw/c), with positive multiplier."""
    if not 0<L<=1 or any(sum(key)>d for key in poly):
        raise ValueError('domain or total degree')
    b,c=L.numerator,L.denominator
    return {key:v*b**sum(key)*c**(d-sum(key)) for key,v in poly.items()}


def verify(file,n,direct=False):
    N,m,f,M=t.read(file)
    if N!=n or N not in CASES or m!=12:
        raise ValueError('unexpected certificate dimensions')
    p,q,_=t.polynomial(N,m,f,M)
    s=CASES[N][0]
    L=(1+s)*Q(7,10)
    p,q=scale(p,L,2*m),scale(q,L,3)
    if direct:
        a,_=t.controls(p,2*m)
        b,_=t.controls(q,2*m)
        counts=t.audit(a,b,2*m)
    else:
        counts=t.branch(p,q,m)
    print('Excluded',N,'at',s,'degree parameter',m,'boxes',counts,'sum',sum(counts),flush=True)
    return counts


def run(n,direct=False):
    s,expected,endpoint=CASES[n]
    file=t.DEFAULT.with_name(f'upper7-{n}.txt')
    if gridcheck.check(file)!=(n,12,15625):
        raise ArithmeticError('interpolation')
    counts=verify(file,n,direct)
    if not direct and counts!=expected:
        raise ArithmeticError('unexpected subdivision tree')
    lo,hi=angle(s*s)
    if hi!=Q(endpoint):
        raise ArithmeticError('angle bound')
    print(n,'optimal minimum angle strictly below',decimal(hi,15),'degrees',flush=True)


if __name__=='__main__':
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('size',type=int,nargs='?',choices=CASES)
    cli.add_argument('--direct',action='store_true',help='use degree 24 in each coordinate')
    opt=cli.parse_args()
    for n in ([opt.size] if opt.size else CASES):
        run(n,opt.direct)
