"""Verify an isolated algebraic configuration by an integer contraction test.

The floating inverse only proposes a preconditioner. Its entries are converted
to integers. Every assertion uses the resulting rationals and polynomial data.
Run with Python 3.10+, no packages. See paper/rigidity.tex.
"""
from fractions import Fraction as Q
from itertools import combinations
from math import prod, isqrt
from pathlib import Path
from orbit import START, orbits, extras

N=23
S=10**70                     # denominator of the center
D=10**14                     # denominator of the preconditioner
R=10**42                     # radius = 1/R
M=10**12                     # denominator of integer coordinates
EXAMPLES=((0,16),(0,34),(0,48),(0,65),(16,33),(16,56),(16,67),
          (32,48),(32,56),(32,66),(48,56),(48,64),(56,66),(64,66))


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


class Poly(dict):
    """Sparse integer polynomials in the ordered parameters."""
    def __init__(self, terms):
        if type(terms) is int:
            terms={():terms}
        super().__init__((k,v) for k,v in terms.items() if v)

    def __add__(self,other):
        r=dict(self)
        for k,c in Poly(other).items():
            r[k]=r.get(k,0)+c
        return Poly(r)

    __radd__=__add__

    def __neg__(self):
        return Poly({k:-v for k,v in self.items()})

    def __sub__(self,other):
        return self+(-other)

    def __rsub__(self,other):
        return other+(-self)

    def __mul__(self,other):
        r={}
        for a,x in self.items():
            for b,y in Poly(other).items():
                k=tuple(sorted(a+b))
                r[k]=r.get(k,0)+x*y
        return Poly(r)

    __rmul__=__mul__

    def reduce(self):
        # Equality modulo c^2+s^2=1, c and s are variables 1 and 2.
        r=Poly(0)
        for k,a in self.items():
            if k.count(1)<2:
                r+=Poly({k:a})
            else:
                q=list(k)
                q.remove(1)
                q.remove(1)
                r+=Poly({tuple(q):a,tuple(sorted(q+[2,2])):-a}).reduce()
        return r

    def value(self,x,degree=4):
        return sum(a*prod(x[i] for i in k)*S**(degree-len(k)) for k,a in self.items())

    def derivative(self,i):
        return Poly({k[:k.index(i)]+k[k.index(i)+1:]:a*k.count(i)
                     for k,a in self.items() if i in k})

    def weight(self):
        require(all(len(k)<=4 for k in self),'degree')
        return sum(map(abs,self.values()))


def inner(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def system():
    z=[Poly({(i,):1}) for i in range(N)]
    t,c,s,h=z[:4]
    O=orbits(z)
    X=[[Poly(a) for a in u] for u in sum(O,[])]
    norm=[(inner(u[0],u[0])-1).reduce() for u in O]
    diff=[(inner(X[a],X[b])-t).reduce() for a,b in EXAMPLES]
    f=[c*c+s*s-1,t+4*h*h-1]+norm+diff
    require(len(f)==N and len(X)==68,'system size')
    return f,X


def inverse_proposal(j):
    n=len(j)
    a=[[x/S**3 for x in row]+[float(k==i) for k in range(n)]
       for i,row in enumerate(j)]
    for i in range(n):
        k=max(range(i,n),key=lambda k:abs(a[k][i]))
        a[i],a[k]=a[k],a[i]
        a[i]=[x/a[i][i] for x in a[i]]
        for k in range(n):
            if k!=i:
                a[k]=[x-a[k][i]*y for x,y in zip(a[k],a[i])]
    return [[round(D*x) for x in r[n:]] for r in a]


def isolate(f,rebuild=False,seed=START,filename='parameters.txt'):
    size=len(f)
    x=[int(Q(v.strip())*S) for v in seed.split(',')]
    require(len(x)==size,'parameter count')
    deriv=[[p.derivative(j) for j in range(size)] for p in f]
    def jac(z):
        return [[p.value(z,3) for p in row] for row in deriv]
    B=inverse_proposal(jac(x))
    if rebuild:
        for _ in range(5):
            y=[p.value(x) for p in f]
            x=[a-round(Q(inner(u,y),D*S**3)) for a,u in zip(x,B)]
    else:
        path=Path(__file__).resolve().parents[1]/'data'/filename
        digits=[Q(v)*S for v in path.read_text().splitlines()]
        require(len(digits)==size and all(v.denominator==1 for v in digits),'rational center')
        x=[int(v) for v in digits]
    require(max(map(abs,x))<S,'unit box')
    require(max(p.weight() for p in f)<=100,'coefficient sum')
    require(max(sum(map(abs,u)) for u in B)<100*D,'inverse norm')
    J=list(zip(*jac(x)))
    error=max(sum(abs(inner(b,u)-int(i==j)*D*S**3) for j,u in enumerate(J))
              for i,b in enumerate(B))
    require(error*10**8<D*S**3,'inverse residual')
    require(max(abs(p.value(x)) for p in f)*1000*R<S**4,'root residual')
    # On the box |z_i|<=2 the Jacobian varies in infinity norm by at most
    # 4*3*4*100/R. Hence the map z-B F(z) contracts the box into itself.
    require(Q(1,10**8)+Q(480000,R)<Q(1,2),'contraction')
    return x


def core(rebuild=False):
    f,X=system()
    x=isolate(f,rebuild)
    t=Poly({(0,):1})
    ops=[q-f[1] for q in f[2:4]]+f[9:]
    for p in X:
        require((inner(p,p)-1).reduce() in f[2:9],'normalization identity')
    edges=[]
    for i,j in combinations(range(68),2):
        p=(inner(X[i],X[j])-t).reduce()
        if p in ops:
            edges.append((i,j))
        else:
            require(p.weight()<=100 and p.value(x)*10000 < -S**4,'inactive product')
    require(len(edges)==586,'edge count')
    require([sum(i in pair for pair in edges) for i in range(68)]==
            [18]*16+[20]*16+[13]*16+[15]*8+[19]*8+[17]*2+[25]*2,'degrees')
    require(Q('0.45254380912131574860034674650064571753') < Q(x[0],S)-Q(1,R)
            and Q(x[0],S)+Q(1,R) < Q('0.45254380912131574860034674650064571754'),
            'printed root interval')
    Z=[]
    for row in X:
        q=[]
        for p in row:
            require(p.weight()<=2,'coordinate weight')
            q.append(round(Q(p.value(x),S**4)*M))
        Z.append(q)
    # Coordinate error <= 1/(2M)+64/R < 1/M. All 12 extra rows are
    # independent integer directions. Check against Z/M at 0.452, leaving
    # slack far larger than sqrt(7)/M. Check extras against one another too.
    require(Q(4525,10000)<Q(x[0],S)-Q(1,R),'angle margin')
    W=extras()
    def below(a,b,na,nb):
        v=inner(a,b)
        return v<=0 or v*v*1000**2<452**2*na*nb
    for i,w in enumerate(W):
        q=inner(w,w)
        require(q>0 and all(below(w,v,q,M*M) for v in Z),'extra vs core')
        require(all(below(w,v,q,inner(v,v)) for v in W[:i]),'extra vs extra')
    return x,X,Z,edges


def rounded_rows(x,X,places=32):
    d=10**places
    rows=[[round(Q(p.value(x)*d,S**4)) for p in row] for row in X]
    for u in extras():
        norm=isqrt(inner(u,u)*10**100)
        rows.append([round(Q(t*d*10**50,norm)) for t in u])
    def fmt(v):
        return ('-' if v<0 else '')+f'{abs(v)//d}.{abs(v)%d:0{places}d}'
    return ''.join(','.join(map(fmt,row))+'\n' for row in rows)


def decimal(a,k):
    return f'{a//10**k}.{a%10**k:0{k}d}'


if __name__=='__main__':
    import sys
    x,X,Z,edges=core('--write' in sys.argv)
    print('Certified 23 equations, 68 unit rows, 586 contacts and 12 slack rows.')
    print('t in',decimal((x[0]-S//R)//(S//10**38),38),
          decimal((x[0]+S//R)//(S//10**38)+1,38))
    if '--write' in sys.argv:
        folder=Path(__file__).resolve().parents[1]/'data'
        (folder/'orbit7-80.csv').write_text(rounded_rows(x,X))
        (folder/'parameters.txt').write_text(''.join(str(Q(v,S))+'\n' for v in x))
