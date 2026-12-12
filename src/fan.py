"""Certify a covering bound for normalized decimal directions by an integer cone fan.

--build only: SciPy suggests cones. Verification needs the standard library.
Each row B[i] is an unscaled rational direction with a common denominator
cleared. No component is rounded. See docs/fan.md for the proof.
"""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from math import lcm, isqrt
from pathlib import Path
import gzip


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def readpoints(path):
    rows=[[Q(z) for z in line.split(',')] for line in Path(path).read_text().splitlines()]
    scale=lcm(*(z.denominator for row in rows for z in row))
    b=[tuple(int(z*scale) for z in row) for row in rows]
    if not b or any(len(x)!=len(b[0]) or not any(x) for x in b):
        raise ValueError("input shape or zero direction")
    return b


def plane(B):
    # Fraction-free elimination for A h = 1, local orientation sign included.
    n=len(B)
    a=[list(r)+[1] for r in B]
    previous=1
    orientation=1
    for j in range(n-1):
        if not a[j][j]:
            p=next((i for i in range(j+1,n) if a[i][j]),None)
            if p is None:
                raise ValueError("singular cone")
            a[p],a[j]=a[j],a[p]
            orientation*=-1
        pivot=a[j][j]
        for i in range(j+1,n):
            row=a[i]
            row[j+1:]=[(pivot*x-row[j]*y)//previous
                       for x,y in zip(row[j+1:],a[j][j+1:])]
        previous=pivot
    det=a[-1][-2]
    if det==0:
        raise ValueError("singular cone")
    orientation*=1 if det>0 else -1
    den=abs(det)
    h=[]
    for i in reversed(range(n)):
        h.insert(0,(den*a[i][-1]-dot(a[i][i+1:-1],h))//a[i][i])
    if any(dot(row,h)!=den for row in B):
        raise ArithmeticError("bad normal")
    return orientation,h,den


def nudge(b, digits):
    """Tiny deterministic perturbation to separate almost dependent facets.
    Applied only to the cone fan. Bound its effect on the *original* directions.
    """
    if not digits:
        return b,Q(0)
    if not 3<=digits<=16:
        raise ValueError('invalid nudge precision')
    scale=10**(digits+3)
    a=max(abs(t) for x in b for t in x)
    def noise(i,j):
        h=sha256(f'{i},{j}'.encode('ascii')).hexdigest()
        return int(h[:10],16)%2001-1000
    d=[tuple(t*scale+a*noise(i,j) for j,t in enumerate(x)) for i,x in enumerate(b)]
    # Equalize radii to high precision to keep almost flat simplices useful.
    def rescale(x):
        den=isqrt(dot(x,x)*10**54)
        return tuple((v*10**51+den//2)//den for v in x)
    d=[rescale(x) for x in d]
    # The squared chord is 2-2*cos. Round the denominator upward.
    if any(dot(x,y)<=0 for x,y in zip(b,d)):
        raise ValueError('perturbation too large')
    worst=max(2-Q(2*dot(x,y),isqrt(dot(x,x)*dot(y,y))+1) for x,y in zip(b,d))
    tol=Q(isqrt(10**40*worst.numerator//worst.denominator)+1,10**20)
    return d,tol


def suggest(b,path,common_scale=None):
    from scipy.spatial import ConvexHull
    import numpy as np
    points=np.asarray(b,dtype=float)
    if common_scale is None:
        points/=np.linalg.norm(points,axis=1,keepdims=True)
    else:
        points/=common_scale
    hull=ConvexHull(points)
    if not np.all(hull.equations[:,-1]<0):
        raise ValueError("origin outside hull or on boundary")
    cells=sorted(tuple(sorted(map(int,c))) for c in hull.simplices)
    data=''.join(' '.join(str(i+1) for i in c)+'\n' for c in cells).encode('ascii')
    Path(path).write_bytes(gzip.compress(data,mtime=0))


def verify(b,path,common_scale=None,callback=None):
    q=[dot(x,x) for x in b]
    # A common scale means unnormalized vectors b[i]/common_scale.
    if common_scale is not None:
        q=[common_scale**2]*len(b)
    maxq=max(q)
    n=len(b[0])
    ridges={}
    count=0
    num,den=1,0
    worst=None
    prev=None
    # Plain text in the arXiv ancillary directory, gzip in the repository.
    txt = Path(path).with_suffix('.txt')
    source = (txt.open('r',encoding='ascii') if not Path(path).exists() and txt.is_file()
              else gzip.open(path,'rt',encoding='ascii'))
    with source as f:
        for line in f:
            face=tuple(int(s)-1 for s in line.split())
            if (len(face)!=n or tuple(sorted(set(face)))!=face or
                face[0]<0 or face[-1]>=len(b) or (prev is not None and face<=prev)):
                raise ValueError('malformed cell')
            prev=face
            count+=1
            o,h,a=plane([b[i] for i in face])
            for j in range(n):
                ridge=face[:j]+face[j+1:]
                state=ridges.get(ridge,0)
                if state not in (0,-o):
                    raise ValueError(f'unpaired orientation at {ridge}')
                ridges[ridge]=2 if state else o
                o=-o
            if callback is not None:
                callback(h,a)
            s,t=a*a,dot(h,h)*maxq
            if s*den<num*t:
                num,den,worst=s,t,(h,face)
    if not count or any(s!=2 for s in ridges.values()):
        raise ValueError('incomplete fan')
    # The ray through the worst normal gives an upper bound too.
    h,face=worst
    upper=max(Q(dot(x,h)**2,dot(h,h)*q[i]) for i,x in enumerate(b) if dot(x,h)>0)
    if upper<Q(num,den):
        raise ArithmeticError('inconsistent witness')
    return count,len(ridges),Q(num,den),upper,tuple(j+1 for j in face)


def grid(x,up=False):
    p=x.numerator*10**36
    r=isqrt(p//x.denominator)
    if up and r*r*x.denominator!=p:
        r+=1
    return f'{r//10**18}.{r%10**18:018d}'


if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('directions',type=Path)
    p.add_argument('cones',type=Path)
    p.add_argument('--build',action='store_true')
    p.add_argument('--exclude',type=Q)
    p.add_argument('--nudge',type=int,default=0)
    a=p.parse_args()
    b,margin=nudge(readpoints(a.directions),a.nudge)
    if a.build:
        suggest(b,a.cones)
    count,n,lo,hi,face=verify(b,a.cones)
    lower=Q(grid(lo))-margin
    upper=Q(grid(hi,True))+margin
    print(a.directions.name,'cones',count,'ridges',n,'insertion cosine',
          grid(lower*lower) if lower>0 else 0,grid(upper*upper,True),
          'normal from rows',face,'nudge',a.nudge,'error',margin,flush=True)
    if a.exclude is not None and (a.exclude<0 or lower<=a.exclude):
        raise SystemExit("requested exclusion was not established")
