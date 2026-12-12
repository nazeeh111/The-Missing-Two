"""Independent evaluation on a complete grid by closed Gegenbauer coefficients."""
from itertools import product
from math import comb,factorial,prod
from fractions import Fraction as F
import threepoint as a
import sys


def coeff(n,k):
    root=F(n-2,2)
    return [(-1)**i*2**(k-2*i)*prod((root+j for j in range(k-i)),start=F(1))/
            (factorial(i)*factorial(k-2*i)*comb(n+k-3,k)) for i in range(k//2+1)]


def exact_scalar(z,amp,norm,q):
    return sum(b*z**(q-2*i)*amp**i for i,b in enumerate(coeff(norm,q)))


def check(name):
    N,m,f,M=a.read(name)
    deg=2*m
    n=deg+1
    V=list(range(n))
    S,G,den=a.polynomial(N,m,f,M)
    # Introduce an extra common denominator for evaluation on the grid.
    den*=deg**deg
    C,scale=a.controls(S,deg)
    ctr,_=a.controls(G,deg)
    # Evaluate with integer Bernstein weights on a full Cartesian grid.
    Z=[[comb(deg,i)*j**i*(deg-j)**(deg-i) for i in V] for j in V]
    def grid(A):
        for _ in range(3):
            vec=[A[i:i+n] for i in range(0,len(A),n)]
            A=[sum(x*y for x,y in zip(u,v)) for u in Z for v in vec]
        return A
    actual=grid(C)
    gram=grid(ctr)
    D=scale*deg**(3*deg)
    J=7*deg
    s=[10*j-7*deg for j in V]
    p=[]
    for z in s:
        g=F(sum(f),N-1)
        for i,r in enumerate(f,1):
            g+=exact_scalar(z,J**2,7,i)*r/J**i
        p.append(g)
    # Explicit real part of (v+i sin(arccos(v)))^k.
    tval=[[sum(comb(i,2*j)*v**(i-2*j)*(v*v-deg**2)**j for j in range(i//2+1))
           for i in range(m+1)] for v in range(-deg,deg+1,2)]
    matrices=[]
    pol=[]
    for k,B in enumerate(M):
        r=m-k
        A=[[u[i]*deg**(r-i) for i in range(r+1)] for u in tval]
        W=[[sum(x*b for x,b in zip(u,col)) for col in B] for u in A]
        coeffs=coeff(6,k)
        norm=J**(2*k)*deg**(2*r)
        pol.append([v*(N-2)*den/norm for v in coeffs])
        if any(v.denominator!=1 for v in pol[-1]):raise ArithmeticError('scale')
        signed=[[sum(x*y for x,y in zip(u,v)) for v in A] for u in W]
        matrices.append(signed)
        for i,z in enumerate(s):
            p[i]+=F((J**2-z*z)**k*signed[i][i],norm)
    P=[int(v*den) for v in p]
    if any(w!=v*den for w,v in zip(P,p)): raise ArithmeticError('pair scale')
    pol=[list(map(int,r)) for r in pol]
    def first(i,j,k):
        r=s[k]*J-s[i]*s[j]
        e=(J**2-s[i]**2)*(J**2-s[j]**2)
        total=P[i]
        for a,h in enumerate(pol):
            total+=matrices[a][i][j]*sum(b*r**(a-2*l)*e**l for l,b in enumerate(h))
        return total
    count=0
    for i,j,k in product(V,repeat=3):
        pos=(i*n+j)*n+k
        z=sorted((i,j,k))
        orig=(z[0]*n+z[1])*n+z[2]
        if actual[pos]!=actual[orig] or gram[pos]!=gram[orig]:
            raise ArithmeticError('symmetry')
        if pos!=orig:continue
        gram_num=J**3+2*s[i]*s[j]*s[k]-J*(s[i]**2+s[j]**2+s[k]**2)
        if gram[pos]*deg**3!=gram_num*D:
            raise ArithmeticError('gram')
        h=first(i,j,k)+first(j,k,i)+first(k,i,j)
        if actual[pos]*deg**deg!=h*D:
            raise ArithmeticError((i,j,k))
        count+=1
    print('All',n**3,'polynomial and determinant values match the explicit formulas,',
          count,'permutation classes.',flush=True)
    return N,m,n**3


if __name__=='__main__':
    for file in sys.argv[1:] or [a.DEFAULT]:
        check(file)
