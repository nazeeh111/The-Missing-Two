"""Rational harmonic weights for pointwise tests of spherical-code completions.

S,B,C,D are the weights of the required signs, paired axes, singletons and
two auxiliary directions at each empty position. All signs have one parity.
"""
from fractions import Fraction as Q
from pathlib import Path
from math import isqrt, lcm
from functools import cache
from argparse import ArgumentParser
import subprocess
from io import StringIO
import sys

DATA=Path(__file__).resolve().parents[1]/'data/weights7.txt'
GRID=2048
SCALE=10**6
DEG=(1,2,3,4,5,9)
MASKS=tuple(tuple(j for j in range(128) if j.bit_count()%2==o) for o in (0,1))
EXPECTED={
    (79, 13, 1, 0): (20418661, 1189, 30532),
    (79, 11, 2, 0): (20944755, 4909, 244816),
    (79, 11, 2, 1): (21203725, 9232, 430794),
    (80, 16, 1, 0): (18856224, 617, 9506),
    (80, 14, 2, 0): (17741587, 419, 25382),
    (80, 14, 2, 1): (18114177, 190, 2801),
    (80, 12, 3, 0): (19782814, 3024, 145806),
    (80, 12, 3, 1): (19793480, 2682, 122710),
    (80, 11, 4, 0): (18486751, 4020, 216859),
    (80, 11, 4, 1): (18056428, 5977, 417277),
    (80, 11, 4, 2): (18493919, 3354, 115912),
}


def g(z):
    """Negative of the normalized degree-nine polynomial at z/7."""
    return Q((3-z)*((2*z-30)*z+137)*(((4*z+36)*z+91)*z+60)**2,16739727)


def kernels():
    # P_j for dimension 7 at z/7, scaled by its coefficient in f.
    p=[[Q(1)]+[Q(0)]*9,[Q(0),Q(1,7)]+[Q(0)]*8]
    for j in range(1,9):
        prev=p[j-1]
        shifted=[Q(0)]+p[j][:-1]
        p.append([((2*j+5)*u/7-j*v)/(j+5) for u,v in zip(shifted,prev)])
    coeff=(Q(3216722173,33),Q(2799639990,11),Q(273537831770,663),
           Q(4259105088,11),Q(618358303584,2717),Q(23612624896,323))
    out={j:[a*t/16739727 for t in p[j]] for a,j in zip(coeff,DEG)}
    if any(1+g(z)+sum(sum(v[i]*z**i for i in range(10)) for v in out.values())
           for z in range(-2,8)):
        raise ArithmeticError('polynomial identity')
    return out


K=kernels()


def ceilroot(n):
    return isqrt(n-1)+1 if n else 0


class Lower:
    """Lower bounds on closed intervals with endpoints integral in units of 1/h."""
    def __init__(self,p,h):
        self.offset=8*h
        # A bound on |p''| over [-8,8] covers the outward-rounded domain.
        bound=sum(i*(i-1)*abs(x)*8**(i-2) for i,x in enumerate(p) if i>=2)
        shift=bound/(8*h*h)
        coeff=[x*SCALE/h**i for i,x in enumerate(p)]
        coeff[0]-=shift*SCALE
        den=lcm(*(z.denominator for z in coeff))
        c=[int(z*den) for z in reversed(coeff)]
        def value(j):
            y=0
            for v in c:
                y=y*j+v
            return y//den
        # Store minima of runs of 1,2,4,... consecutive endpoints.
        a=[value(i) for i in range(-self.offset,self.offset+1)]
        self.table=[a]
        span=1
        while 2*span<=2*self.offset+1:
            a=list(map(min,a,a[span:]))
            self.table.append(a)
            span*=2

    def __call__(self,lo,hi):
        if lo>hi or lo< -self.offset or hi>self.offset:
            raise ValueError('invalid interval')
        j=(hi-lo+1).bit_length()-1
        a=self.table[j]
        return min(a[lo+self.offset],a[hi+self.offset-(1<<j)+1])


def tighten(lo,hi,h):
    """Widened square roots, three rounds. Inconsistent boxes are empty."""
    n=7*h*h
    for _ in range(3):
        for i in range(5,-1,-1):
            lo[i]=max(lo[i],lo[i+1])
        for i in range(1,7):
            hi[i]=min(hi[i],hi[i-1])
        if any(x>y for x,y in zip(lo,hi)):
            return False
        f=sum(x*x for x in lo)
        z=sum(x*x for x in hi)
        if f>n or z<n:
            return False
        changed=False
        for i,(x,y) in enumerate(zip(lo,hi)):
            low=isqrt(max(0,n-z+y*y))
            high=ceilroot(n-f+x*x)
            if low>x:
                changed=True
                lo[i]=low
            if high<y:
                changed=True
                hi[i]=high
            if lo[i]>hi[i]:
                return False
        if not changed:
            break
    return True


def read(path=DATA):
    for line in path.read_text().splitlines():
        n,m,a,t,*coeff=map(int,line.split())
        if len(coeff)!=16 or not (79<=n<=80 and 0<=m<=32 and 0<=t<=a//2 and a-t<=7):
            raise ValueError('field parameters')
        weights=[Q(i,100000) for i in coeff]
        yield (n,m,a,t),tuple(dict(zip(indices,weights[start:]))
                             for indices,start in ((DEG,0),((2,4),6),(DEG,8),((2,4),14)))


def evalpoly(p,z):
    return sum(a*z**j for j,a in enumerate(p))


def threshold(case,F):
    n,m,a,t=case
    r,u=64-m,n-78+m+a
    b,k=7-a+t,a-2*t
    S,B,C,D=F
    # Deleting m signs leaves exactly (64-2m)*d_i + c_i ordered
    # pairs of type i, where c_i counts that type within the m deletions.
    ss=[sum(S[j]**2*evalpoly(K[j],z) for j in DEG) for z in (7,3,-1,-5)]
    SS=r*ss[0]+(64-2*m)*sum(x*d for x,d in zip(ss[1:],(21,35,7)))
    SS+=m*(m-1)*max(ss[1:])
    AA=even=odd=0
    for j,p in K.items():
        v=sum(x*7**(i//2) for i,x in enumerate(p))
        d=evalpoly(p,7)
        if j%2:
            AA+=k*d*C[j]**2
            odd+=S[j]*C[j]*v
        else:
            L=2*b*B[j]+k*C[j]+2*t*D[j]
            J=4*b*B[j]**2+k*C[j]**2+4*t*D[j]**2
            AA+=(d-p[0])*J+p[0]*L**2
            even+=S[j]*L*v
    q=Q(isqrt(7*10**30)+1,10**15)
    SA=2*r*even+2*m*k*abs(odd)*q
    return (-u*g(7)-u*u+SS+AA+SA)/(2*u)-r


def polynomials(F):
    # The full sign sum has only one surviving nonconstant degree (four).
    # Distribute it over all seven coordinates, even the empty positions.
    S,B,C,D=F
    def combine(weights,shift=0):
        return [sum(weights[j]*K[j][i] for j in weights) + Q(shift)*K[4][i]
                for i in range(10)]
    def neg(weights,scale=1):
        return combine({j:-scale*w for j,w in weights.items()},Q(128,49)*(S[4]-1))
    keep=combine({j:Q(-1) for j in DEG})
    keep[0]-=1
    drop=combine({j:S[j]-1 for j in DEG})
    return keep,drop,neg(B,2),neg(C),neg(D,2)


def arrays(F,h):
    return [Lower(p,h) for p in polynomials(F)]


def export(cases,h,stream):
    print(len(cases),h,file=stream)
    for case,F in cases:
        print(*case,(SCALE*threshold(case,F))//1,file=stream)
        for p in arrays(F,h):
            print(' '.join(map(str,p.table[0])),file=stream)


def verify(case,F,h=GRID):
    n,m,a,t=case
    k=a-2*t
    goal=(SCALE*threshold(case,F))//1
    stay,lost,pair,one,empty=arrays(F,h)

    @cache
    def axis(x,y):
        z=isqrt(7*x*x)
        w=ceilroot(7*y*y)
        single=one(-w,-z)
        free=empty(z,w)
        if z>3*h+1:
            return None,single,free
        top=min(w,3*h+1)
        return pair(z,top),min(single,one(z,top)),free

    def accept(lo,hi,parity):
        d={(0,0):0}
        for x,y in zip(lo,hi):
            p,q,u=axis(x,y)
            new={}
            for (i,j),value in d.items():
                for key,extra in (((i,j),p),((i+1,j),u),((i,j+1),q)):
                    if key[0]>t or key[1]>k or extra is None:
                        continue
                    if key not in new or value+extra<new[key]:
                        new[key]=value+extra
            d=new
        if (t,k) not in d:
            return True
        total=d[t,k]
        lower,upper=[0],[0]
        for l,r in zip(lo,hi):
            lower=[x+l for x in lower]+[x-r for x in lower]
            upper=[x+r for x in upper]+[x-l for x in upper]
        # First count every sign as omitted. Keep exactly the 64-m
        # cheapest available differences. A negative cost is allowed.
        diff=[]
        for j in MASKS[parity]:
            low=max(-7*h,lower[j])
            high=min(7*h,upper[j])
            if low>high:
                return True
            v=lost(low,high)
            total+=v
            if low<=3*h+1:
                diff.append(stay(low,min(3*h+1,high))-v)
        return len(diff)<64-m or total+sum(sorted(diff)[:64-m])>goal

    counts=[0,0]
    def visit(lo,hi,parity):
        if not tighten(lo,hi,h):
            counts[0]+=1
            return
        if accept(lo,hi,parity):
            counts[1]+=1
            return
        i=max(range(7),key=lambda i:hi[i]-lo[i])
        if hi[i]-lo[i]<=1:
            raise ArithmeticError(('unresolved',case,parity,lo,hi))
        l,r=hi.copy(),lo.copy()
        l[i]=r[i]=(lo[i]+hi[i])//2
        visit(lo.copy(),l,parity)
        visit(r,hi.copy(),parity)
    for o in range(2):
        visit([h]+[0]*6,[ceilroot(7*h*h)]*(a-t)+[ceilroot(((3*h+1)**2+6)//7)]*(7-a+t),o)
    print(*case,goal,*counts,flush=True)
    return (goal,*counts)


def cases():
    inputs=list(read())
    if [c for c,_ in inputs]!=list(EXPECTED):
        raise ArithmeticError('case list')
    return inputs


def run(executable=None,rows=None):
    inputs=cases()
    if rows is not None:
        if any(i<1 or i>len(inputs) for i in rows):
            raise ValueError('row index')
        inputs=[inputs[i-1] for i in rows]
    if executable is None:
        for case,F in inputs:
            if verify(case,F)!=EXPECTED[case]:
                raise ArithmeticError(('weighted tree',case))
    else:
        # Only an explicitly named executable is launched. Python computes
        # the rational polynomials, the thresholds and every endpoint.
        stream=StringIO()
        export(inputs,GRID,stream)
        done=subprocess.run([str(Path(executable).resolve())],input=stream.getvalue(),
                            stdout=subprocess.PIPE,text=True,check=True)
        actual=[tuple(map(int,line.split())) for line in done.stdout.splitlines()]
        if actual!=[c+EXPECTED[c] for c,F in inputs]:
            raise ArithmeticError('external tree mismatch')
        print(done.stdout,end='')
    print('Harmonic tests passed for',len(inputs),'cases,',
          sum(sum(EXPECTED[c][1:]) for c,F in inputs),'terminal boxes.',flush=True)


if __name__=='__main__':
    parser=ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--export',action='store_true',help='emit the integer grid tables')
    mode.add_argument('--box-checker',type=Path,help='use a compiled copy of boxes.cpp')
    parser.add_argument('--row',type=int,nargs='+',help='one-based parameter rows')
    cli=parser.parse_args()
    if cli.export:
        if cli.row:
            parser.error('export writes the full set')
        export(cases(),GRID,sys.stdout)
    else:
        run(cli.box_checker,cli.row)
