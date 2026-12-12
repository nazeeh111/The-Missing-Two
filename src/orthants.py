"""Integer and rational checks for the signed axis obstruction."""
from fractions import Fraction as Q
from math import isqrt


def expansion(d):
    g = [0,1]
    for _ in range(d):
        n = len(g)-1
        g = [min(max(g[u],q-u)+max(g[q-u],u)
                 for u in range(max(0,q-n),min(q,n)+1))
             for q in range(2*n+1)]
    return g


def check(d, s, n, cutoffs):
    t = 1/Q(s)
    r2 = t*t-d+2
    if not (0<r2<1 and 0<t<d-4 and n>2**(d-1)):
        raise ValueError('parameters')
    def lower(q):
        return Q(isqrt(q.numerator*10**12//q.denominator),10**6)
    a = list(map(Q,cutoffs))
    for u,v in zip(a,a[1:]):
        if not 0<=u<v or 2*v*v>r2:
            raise ArithmeticError('cutoffs')
        if d-6+v-u+lower(r2-u*u)+lower(r2-v*v)-t<=Q(1,10000):
            raise ArithmeticError('gap')
    g = expansion(d-1)
    e = n-2**(d-1)
    counts = [e]
    for _ in range(len(a)-1):
        counts.append(e+g[counts[-1]])
    if 2*counts[-1]<=n:
        raise ArithmeticError('no exclusion')
    return counts


def run():
    for s,n,cuts,want in (('0.43060',65,('0','.0725','.168','.44'),[1,8,27,51]),
                          ('0.43183',66,('0','.1246','.425'),[2,14,39]),
                          ('0.43478',73,('0','.38'),[9,38])):
        if check(7,s,n,cuts)!=want:
            raise ArithmeticError('printed counts')
        print('Signed axes, cosine',s,'exclude',n,'additions by',want)


if __name__=='__main__':
    run()
