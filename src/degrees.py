"""Turn an exact signed squared maximum into a certified angle in degrees.

For the positive cosines used here, Machin's identity and alternating
series for atan and cos suffice. No floating-point inequality is trusted.
"""
from fractions import Fraction as Q
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from check import inspect, decimal


def arctan_inv(n):
    # 26 terms through -x^51/51. The first omitted term is positive.
    lo = sum(Q((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(26))
    return lo,lo+Q(1,53*n**53)


def pi_bounds():
    a,b = arctan_inv(5)
    c,d = arctan_inv(239)
    scale = 10**32
    return Q((16*a-4*d)*scale//1,scale),Q((16*b-4*c)*scale//1+1,scale)


def cosine(x):
    if not 0<x<2:
        raise ValueError('arithmetic range')
    term = total = Q(1)
    for k in range(1,21):
        term *= -x*x/((2*k-1)*(2*k))
        total += term
    return total-term,total


def angle(key,places=15):
    """Prove strict bounds at adjacent multiples of 10^(-places)."""
    if not Q(1,100)<key<Q(9,10) or not 1<=places<=20:
        raise ValueError('expected a positive cosine between 0.1 and sqrt(0.9)')
    pi_lo,pi_hi = pi_bounds()
    scale = 10**places
    # Obtain a quick proposal and correct it by exact tests.
    from math import acos, degrees, sqrt
    i = int(degrees(acos(sqrt(float(key))))*scale)
    def side(j):
        l = cosine(Q(j,180*scale)*pi_hi)[0]
        u = cosine(Q(j,180*scale)*pi_lo)[1]
        if l>0 and l*l>key:
            return -1
        if u>0 and u*u<key:
            return 1
        raise ArithmeticError('endpoint unresolved, use a coarser grid or exact special angle')
    # Exponential bracketing handles proposals even at the last display digit.
    gap = 1
    left,right = i,i+1
    while side(left)!=-1:
        left -= gap
        gap *= 2
    while side(right)!=1:
        right += gap
        gap *= 2
    while right-left>1:
        m = (left+right)//2
        if side(m)<0:
            left=m
        else:
            right=m
    return Q(left,scale),Q(right,scale)


def run(public=None):
    from references import CANDIDATES, WITNESSES, scalar_checks
    references=scalar_checks()
    intervals={}
    for name,n in [('base7',78),('orbit7-80',80),('cells7-81',81)]:
        q=inspect(ROOT/'data'/(name+'.csv'),7,n)[0]
        lo,hi=angle(q)
        intervals[name]=(lo,hi)
        print(name,'minimum angle in degrees',decimal(lo,15),decimal(hi,15),flush=True)
    for name,q in references.items():
        n=WITNESSES[name][0]
        x,y=angle(q)
        a,b=intervals[CANDIDATES[n]]
        if a<=y:
            raise ArithmeticError('nonpositive angle gain')
        print(name,'angle of reference pair',decimal(x,15),decimal(y,15),
              'gain in degrees',decimal(a-y,15),decimal(b-x,15),flush=True)
    if public is not None:
        from references import verify
        verify(public,only80=not (public/'live-7-81.csv').is_file())
    return intervals


if __name__=='__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else None)
