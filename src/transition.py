"""Exact completion threshold for the algebraic 68-point configuration.

The only optional numerical step is --build, which suggests two lists of cones.
The certificate and both comparisons use rational arithmetic throughout.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from math import isqrt
from pathlib import Path
from algebraic import M,R,S,core,inner,require
from fan import verify,suggest,grid

ROOT=Path(__file__).resolve().parents[1]
UPPER=Q(45461,100000)
LOW=Q(45460795668770,10**14)
HIGH=Q(45460795668771,10**14)
BETA=85235
GAMMA=85335
CAP=85283
LIMIT=Q(852825,10**6)


def sqrt_down(x,digits=30):
    return Q(isqrt(x.numerator*10**(2*digits)//x.denominator),10**digits)


class Box:
    def __init__(self,a,b=None):
        self.a=Q(a)
        self.b=Q(b) if b is not None else self.a
        require(self.a<=self.b,'reversed interval')

    def __add__(self,y):
        y=box(y)
        return Box(self.a+y.a,self.b+y.b)

    __radd__=__add__

    def __neg__(self):
        return Box(-self.b,-self.a)

    def __sub__(self,y):
        return self+(-y)

    def __rsub__(self,y):
        return (-self)+y

    def __mul__(self,y):
        y=box(y)
        terms=(self.a*y.a,self.a*y.b,self.b*y.a,self.b*y.b)
        return Box(min(terms),max(terms))

    __rmul__=__mul__

    def __truediv__(self,y):
        y=box(y)
        require(y.a>0,'nonpositive denominator')
        return self*Box(1/y.b,1/y.a)

    def sqrt(self):
        require(self.a>=0,'radicand')
        return Box(sqrt_down(self.a),sqrt_down(self.b)+Q(1,10**30))

    def absolute(self):
        return max(abs(self.a),abs(self.b))


def box(x):
    return x if isinstance(x,Box) else Box(x)


def normalize(row):
    norm=box(inner(row,row)).sqrt()
    return [box(y)/norm for y in row]


def geometry(x):
    # Enclosures of the two layer centres and of their sum and difference.
    a,b,d,e=[Box(Q(y,S)-Q(1,R),Q(y,S)+Q(1,R)) for y in x[4:8]]
    P=[(a+d)/2,(b+e)/2]
    W=[(d-a)/2,(e-b)/2]
    q=inner(P,P).sqrt()
    u=inner(W,W).sqrt()
    v=[t/q for t in P]
    w=[t/u for t in W]
    require(Q(215,1000)<q.a<=q.b<Q(216,1000),'q range')
    require(Q(518,1000)<u.a<=u.b<Q(519,1000),'u range')
    require(Q(x[3],S)-Q(1,R)>Q(369,1000),'sign scale')
    def eq(y):
        return q*box((1+y)/2).sqrt()+u*box((1-y)/2).sqrt()-y
    require(eq(LOW).a>0 and eq(HIGH).b<0 and HIGH<UPPER,'threshold bracket')
    require(2*LIMIT**2-1>UPPER,'cap diameter')
    require(Q(BETA+GAMMA-1,100000)**2>2+2*UPPER,'polar margin')
    return v,w


def insertion(Z,v,w):
    # Row order: 8 images, two fifth-axis rows, antipode of v, two poles.
    Y=[]
    for k in (0,2):
        a,b=850037,-152102
        for _ in range(4):
            y=[0]*4
            y[k:k+2]=a,b
            Y.append(normalize(y+[0,-354972,-358187]))
            a,b=-b,a
    for i in (868680,-868680):
        Y.append(normalize([0]*4+[i,-315625,-381807]))
    Y.append([Box(0)]*5+[-t for t in v])
    t=Box(LOW,HIGH)
    c=((1+t)/2).sqrt()
    d=((1-t)/2).sqrt()
    for sign in (-1,1):
        Y.append([Box(0)]*5+[c*a+sign*d*b for a,b in zip(v,w)])
    for i,y in enumerate(Y):
        for j,row in enumerate(Z):
            if (i==11 and j<16) or (i==12 and 16<=j<32):
                continue  # these are identities by the definition of the root
            require(inner(y,row).b/M+Q(3,M)<LOW,('core collision',i,j))
        for j,z in enumerate(Y[:i]):
            if (i,j)!=(12,11):
                require(inner(y,z).b<LOW,('new pair collision',i,j))
    return Y


def normals(Z,v,alpha):
    labels=[]
    for k in (0,2):
        a,b=695931,-125217
        for _ in range(4):
            y=[0]*4
            y[k:k+2]=a,b
            labels.append(y+[0,-446957,-547931])
            a,b=-b,a
    labels.extend([[0]*4+[a,-446957,-547931] for a in (707106,-707106)])
    labels.append([0]*5+[632131,774861])
    require(all(inner(z,z)<=10**12 for z in labels),'cap length')
    V=[0]*5+[-6321310,-7748615]
    require(all((a-Q(b,10**7)).absolute()<Q(1,10**7) for a,b in zip(v,V[5:])),
            'approximate pole')
    rows=[]
    for i,row in enumerate(Z+labels+[V]):
        den=M*45461 if i<68 else (10**6*CAP if i<79 else 10**7*alpha)
        def noise(j):
            return int(sha256(f'polar-{i}-{j}'.encode()).hexdigest()[:10],16)%20001-10000
        rows.append([round(Q(x*M*100000,den))+noise(j) for j,x in enumerate(row)])
    # Core entries have error <= 1/M, caps exact, pole <= 1e-7 per entry.
    # The scaling factor is at most 3. Rounding plus noise <= 10001/M.
    require(3*(Q(3,10**7)+Q(10001,M))<Q(1,10**6),'normal error')
    require(HIGH/UPPER+Q(1,10**6)<1 and LIMIT/Q(CAP,100000)+Q(1,10**6)<1,
            'unused labels')
    return rows


def analyze(Z,v,w,build,folder):
    for a,name in [(BETA,'outer'),(GAMMA,'inner')]:
        rows=normals(Z,v,a)
        path=folder/'transition.gz'
        if build and a==BETA:
            suggest(rows,path,M)
        cells=[]
        def include(h,d):
            h=[M*x for x in h]
            if inner(h,h)>=d*d:
                cells.append([Q(x,d) for x in h])
        n,r,lo,hi,_=verify(rows,path,M,include)
        print(name,n,'cones,',r,'ridges, inradius',grid(lo),grid(hi,True),
              'large cells',len(cells),flush=True)
        require(n==10970 and r==38395,'printed fan counts')
        if a==BETA:
            require(lo>Q(1000002,1000000)**2 and not cells,'lower band')
    require(cells,'missing inner faces')
    scale=10**12
    def distance_ceil(q):
        return Q(isqrt(q.numerator*scale**2//q.denominator)+1,scale)
    radii=[distance_ceil(inner(y,y)-1) for y in cells]
    polar=[]
    for y,r in zip(cells,radii):
        a=inner(w,y[5:])
        polar.append(max(a.a,-a.b)-r>Q(2,5))
    worst=Q(0)
    for i,j in combinations_with_replacement(range(len(cells)),2):
        if polar[i] and polar[j]:
            continue
        vec=[a-b for a,b in zip(cells[i],cells[j])]
        worst=max(worst,radii[i]+radii[j]+distance_ceil(inner(vec,vec)))
    print('polar',sum(polar),'nonpolar',len(cells)-sum(polar),'diameter bound',worst,flush=True)
    require(len(cells)==120 and sum(polar)==104,'printed cap counts')
    require(worst<Q(10201,10000) and worst*worst<2-2*UPPER,'two-point diameter')


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('--build',action='store_true')
    p.add_argument('--folder',type=Path,default=ROOT/'data/fans')
    p.add_argument('--witness-only',action='store_true')
    args=p.parse_args()
    x,X,Z,_=core()
    v,w=geometry(x)
    insertion(Z,v,w)
    print('Verified 13 additions at the algebraic threshold in',LOW,HIGH,flush=True)
    if not args.witness_only:
        analyze(Z,v,w,args.build,args.folder)
