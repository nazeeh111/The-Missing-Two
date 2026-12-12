"""Integer certificate for a three-point upper bound in dimension seven."""
from fractions import Fraction
from itertools import product
from math import comb,lcm
from pathlib import Path
from argparse import ArgumentParser

DEFAULT=Path(__file__).resolve().parents[1]/"data/upper7-85.txt"
SMALL=DEFAULT.with_name("upper7.txt")

ONE={(0,0,0):1}


def plus(*terms):
    out={}
    for f,scale in terms:
        for t,v in f.items():
            out[t]=out.get(t,0)+scale*v
    return {t:v for t,v in out.items() if v}


def times(f,g):
    out={}
    for (i,j,k),a in f.items():
        for (x,y,z),b in g.items():
            t=i+x,j+y,k+z
            out[t]=out.get(t,0)+a*b
    return {t:v for t,v in out.items() if v}


def roll(f):
    return {(k,i,j):a for (i,j,k),a in f.items()}


def kernels(order,scale,dimension,A,B):
    """Integer numerators for the Gegenbauer recurrence, starting at degree 0."""
    P=[ONE]
    D=[1]
    for k in range(order):
        P.append(plus((times(A,P[-1]),2*k+dimension-2),
                      (times(B,P[k-1]),-k*(k+dimension-3))))
        D.append(D[-1]*scale*(k+dimension-2))
    return P,D


def positive(M):
    # Exact Schur complements suffice for these small matrices.
    A=[list(map(Fraction,row)) for row in M]
    while A:
        if A[0][0]<=0:
            raise ArithmeticError('matrix not positive definite')
        A=[[u-a*v/A[0][0] for u,v in zip(row[1:],A[0][1:])]
           for row in A[1:] for a in [row[0]]]


def read(file):
    lines=[list(map(int,line.split())) for line in Path(file).read_text().splitlines()]
    N,m=lines[0]
    f=lines[1]
    if N<3 or m<2 or len(f)!=2*m or min(f)<0 or len(lines)!=m+3:
        raise ValueError('coefficient data')
    blocks=[]
    for k,record in enumerate(lines[2:]):
        n=m-k+1
        if len(record)!=n*(n+1)//2:
            raise ValueError('matrix dimensions')
        M=[[0]*n for i in range(n)]
        stream=iter(record)
        for i in range(n):
            for j in range(i,n):
                M[i][j]=M[j][i]=next(stream)
        positive(M)
        blocks.append(M)
    return N,m,f,blocks


def polynomial(N,m,f,blocks):
    # X=7x=10u-7, Y=7y=10v-7, Z=7z=10w-7. The cube is [0,1]^3.
    X={(1,0,0):10,(0,0,0):-7}
    Y,Z=roll(X),roll(roll(X))
    H=plus((ONE,49),(times(X,X),-1))
    A=plus((Z,7),(times(X,Y),-1))
    B=times(H,roll(H))
    P,L=kernels(2*m,7,7,X,plus((ONE,49)))
    Q,M=kernels(m,49,6,A,B)
    D=lcm(L[-1],M[-1],N-1)
    U={(1,0,0):2,(0,0,0):-1}
    T=[ONE,U]
    for k in range(1,m):
        T.append(plus((times(U,T[-1]),2),(T[-2],-1)))
    F=plus((ONE,sum(f)*(D//(N-1))),
           *((P[j],v*(D//L[j])) for j,v in enumerate(f,1)))
    Hk=ONE
    for k,G in enumerate(blocks):
        K=plus(*((times(T[i],roll(T[j])),a)
                 for i,row in enumerate(G) for j,a in enumerate(row)))
        diag={}
        for (i,j,r),v in K.items():
            t=i+j,0,0
            diag[t]=diag.get(t,0)+v
        F=plus((F,1),(times(Hk,diag),D//(49**k)),(times(K,Q[k]),(N-2)*(D//M[k])))
        Hk=times(Hk,H)
    S=plus((F,1),(roll(F),1),(roll(roll(F)),1))
    if any(i+j+k>2*m or S.get((j,i,k))!=a or S.get((k,i,j))!=a
           for (i,j,k),a in S.items()):
        raise ArithmeticError('polynomial degree or symmetry')
    det=plus((ONE,343),(times(X,times(Y,Z)),2),(times(X,X),-7),
             (times(Y,Y),-7),(times(Z,Z),-7))
    return S,det,D


def controls(F,d):
    n=d+1
    scale=lcm(*(comb(d,i) for i in range(n)))
    coeff=[[comb(i,j)*(scale//comb(d,j)) for j in range(i+1)] for i in range(n)]
    V=[F.get(t,0) for t in product(range(n),repeat=3)]
    for k in range(3):
        cols=[V[r:r+n] for r in range(0,len(V),n)]
        V=[sum(x*y for x,y in zip(w,c)) for w in coeff for c in cols]
    return V,scale**3


def split(A,d):
    # Bisect the first axis and move it to the end of the storage order.
    width=len(A)//(d+1)
    v=[A[i:i+width] for i in range(0,len(A),width)]
    lo=[];hi=[]
    for k in range(d,-1,-1):
        lo.append([x<<k for x in v[0]])
        hi.append([x<<k for x in v[-1]])
        v=[[x+y for x,y in zip(u,w)] for u,w in zip(v,v[1:])]
    return [x for u in zip(*lo) for x in u],[x for u in zip(*reversed(hi)) for x in u]


def negative(P,G):
    # Test whether all coefficients of P + lambda G are negative for some lambda >= 0.
    if len(P)!=len(G):
        raise ArithmeticError('coefficient count')
    if max(P)<0:
        return True
    num,den=0,1
    for a,b in zip(P,G):
        if a>=0:
            if b>=0:
                return False
            if a*den>-b*num:
                num,den=a,-b
    # The largest lower endpoint must be strictly below every upper
    # endpoint. Then a small increase of lambda gives strict negativity.
    return all(a*den+b*num<0 for a,b in zip(P,G) if b>0)


def audit(P,G,d,marginal=None):
    counts=[0]*22
    def walk(p,g,location,depth):
        test=p
        if marginal is not None:
            rows=[marginal(depth,i) for i in location]
            if any(len(r)!=d+1 for r in rows) or len(p)!=(d+1)**3:
                raise ArithmeticError('box size')
            test=[x+a+b+c for x,(a,b,c) in zip(p,product(*rows))]
        if negative(test,g):
            counts[depth]+=1
            return
        if depth>=len(counts)-1 or (marginal is None and p[0]>=0 and g[0]>=0):
            raise ArithmeticError(('not certified',location,depth))
        def divide(x,y,prefix):
            j=len(prefix)
            if j==3:
                walk(x,y,prefix,depth+1)
                return
            # Symmetry lets us keep just the boxes with sorted interval
            # indices. Closed boxes cover shared boundaries too.
            for bit,(u,v) in enumerate(zip(split(x,d),split(y,d))):
                z=2*location[j]+bit
                if not prefix or z>=prefix[-1]:
                    divide(u,v,prefix+(z,))
        divide(p,g,())
    walk(P,G,(0,0,0),0)
    while not counts[-1]:
        counts.pop()
    return counts


def elevate(d):
    return [[Fraction(comb(d,i)*comb(d,k-i),comb(2*d,k)) if 0<=k-i<=d else Fraction()
             for i in range(d+1)] for k in range(2*d+1)]


def integer_map(rows):
    out=[]
    for row in rows:
        q=lcm(*(v.denominator for v in row))
        out.append((tuple((i,int(q*a)) for i,a in enumerate(row) if a),q))
    return out


def transfer(d):
    # Propose reduced coefficients by interpolating the even slots of
    # the degree elevation map. Only the checked majorant is used.
    E=elevate(d)
    mat=[row+[Fraction(i==j) for j in range(d+1)] for i,row in enumerate(E[::2])]
    for i in range(d+1):
        pivot=mat[i][i]
        row=mat[i]=[t/pivot for t in mat[i]]
        for j in range(d+1):
            if j!=i and mat[j][i]:
                r=mat[j]
                mat[j]=[t-r[i]*v for t,v in zip(r,row)]
    return integer_map([r[d+1:] for r in mat]),integer_map(E)


def majorant(v,maps):
    # Uniformly increase the proposal until its degree elevation bounds
    # the input slot by slot, using floor division also for negative entries.
    P,E=maps
    u=[sum(v[2*i]*w for i,w in a)//q for a,q in P]
    gap=max(t-sum(u[i]*w for i,w in a)//q for t,(a,q) in zip(v,E))
    return [x+gap for x in u]


def branch(S,G,m):
    # Split off the three identical pure univariate parts, keeping the
    # constant in the remaining tensor. Use common integer scales.
    g=[S.get((i,0,0),0) for i in range(1,2*m+1)]
    rem={(i,j,k):v for (i,j,k),v in S.items() if ((i!=0)+(j!=0)+(k!=0))!=1}
    if any(max(t)>m for t in rem):
        raise ArithmeticError('degree after removing marginals')
    P,p=controls(rem,m)
    H,_=controls(G,m)
    q=lcm(*(comb(2*m,i) for i in range(2*m+1)))
    P=[a*q for a in P]
    single=[p*sum(comb(r,i)*(q//comb(2*m,i))*a for i,a in enumerate(g,1) if i<=r)
            for r in range(2*m+1)]
    maps=transfer(m)
    values={(0,0):single}
    cache={}
    def marginal(d,i):
        key=d,i
        if key not in cache:
            if key not in values:
                marginal(d-1,i//2)
                for a,part in enumerate(split(values[d-1,i//2],2*m)):
                    # One level in three axes multiplies the tensor by
                    # 2^(3m), while a single degree-2m split uses 2^(2m).
                    values[d,i//2*2+a]=[t<<m for t in part]
            cache[key]=majorant(values[key],maps)
        return cache[key]

    return audit(P,H,m,marginal)


def run(file=DEFAULT,direct=False):
    N,m,f,A=read(file)
    S,G,_=polynomial(N,m,f,A)
    if direct:
        P,_=controls(S,2*m)
        H,_=controls(G,2*m)
        counts=audit(P,H,2*m)
    else:
        counts=branch(S,G,m)
    print('Three-point exclusion at size',N,'degree parameter',m,
          'boxes by depth',counts,'total',sum(counts),flush=True)
    return N,m,counts


if __name__=='__main__':
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('file',nargs='?',type=Path,default=DEFAULT)
    cli.add_argument('--direct',action='store_true',
                     help='use full tensor degree without the univariate speedup')
    args=cli.parse_args()
    run(args.file,args.direct)
