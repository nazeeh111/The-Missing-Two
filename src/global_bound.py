"""Exact degree-nine linear programming bound for cosine 3/7 in dimension 7."""
from fractions import Fraction as Q


def multiply_x(row):
    out=[Q(0)]*(len(row)+1)
    for k,c in enumerate(row):
        out[k+1]+=c*Q(k+5,2*k+5)
        if k:
            out[k-1]+=c*Q(k,2*k+5)
    return out


def run():
    # Multiply the monomial factors in the basis of normalized Gegenbauers.
    a = [-3,7]
    b = [137,-210,98]
    c = [60,637,1764,1372]
    if b[2]<=0 or b[1]**2>=4*b[0]*b[2] or 7*a[0]+3*a[1]!=0 or a[1]<=0:
        raise ArithmeticError('sign of polynomial')
    row = [Q(1)]
    for polynomial in (a,b,c,c):
        out = [Q(0)]*(len(row)+len(polynomial)-1)
        for coeff in polynomial:
            for j,value in enumerate(row):
                out[j] += coeff*value
            row = multiply_x(row)
        row = out
    expected = [Q(16739727),Q(3216722173,33),Q(2799639990,11),
                Q(273537831770,663),Q(4259105088,11),Q(618358303584,2717),
                0,0,0,Q(23612624896,323)]
    if row!=expected or min(row)<0 or sum(row)!=1469188900 or sum(row)/row[0]>=88:
        raise ArithmeticError(row)
    print('normalized coefficients',*row,'upper ratio',sum(row)/row[0])


if __name__=='__main__':
    run()
