"""A weighted two-point obstruction for repairs retaining signs and axes.

Box coordinates are sorted absolute values of sqrt(7) times a unit vector.
All geometry, polynomial evaluations and thresholds use integers or fractions.
"""
from fractions import Fraction as Q
from functools import cache
from math import isqrt, lcm

H=4096
SCALE=10**6
N=80
W=Q(13,10)
DEG=(1,2,3,4,5,9)
WEIGHT=dict(zip(DEG,map(Q,('1.30','1.30','1.15','1.45','1.10','1.00'))))
ONE_AXIS={j:W*(Q(9,10) if j%2 else 1) for j in DEG}
MASKS=tuple(tuple(j for j in range(128) if j.bit_count()%2==o) for o in (0,1))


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


def threshold(m,a,t):
    """Upper bound on the mean of the adjusted cost per unknown point."""
    if not (0<=m<=32 and 0<=t<=a//2 and a-t<=7):
        raise ValueError('invalid counts')
    r,b,u=64-m,14-a,N-78+m+a
    k=a-2*t
    # The weights of signs and new points are all one.
    ss=-r*g(7)-r*r-(64-2*m)*(35*g(-1)+7*g(-5))
    aa=even=odd=Q(0)
    for j,p in K.items():
        d=sum(x*7**i for i,x in enumerate(p))  # coefficient of P_j
        w=(ONE_AXIS if a==1 else WEIGHT)[j]
        # K_j(sqrt(7)) is v for even degrees and v*sqrt(7) for odd ones.
        v=sum(x*7**(i//2) for i,x in enumerate(p))
        if j%2:
            aa+=k*w*w*d
            odd+=w*v
        else:
            B=(b-k)*W+k*w
            D=2*(b-k)*W*W+k*w*w
            aa+=(d-p[0])*D+p[0]*B*B
            even+=B*v
    upper=Q(isqrt(7*10**30)+1,10**15)
    sa=2*r*even+2*m*k*abs(odd)*upper
    return (-u*g(7)-u*u+ss+sa+aa)/(2*u)-r-b*W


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


@cache
def costs(h,one_axis=False):
    weight=ONE_AXIS if one_axis else WEIGHT
    sign=[-sum(v[i] for v in K.values())-int(i==0) for i in range(10)]
    pair=[W*(1+(-1)**i)*x for i,x in enumerate(sign)]
    single=[-sum(weight[j]*K[j][i] for j in DEG)-W*int(i==0) for i in range(10)]
    return Lower(sign,h),Lower(pair,h),Lower(single,h)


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


def verify(m,a,t,h=H):
    goal=(SCALE*threshold(m,a,t))//1
    sign,pair,single=costs(h,a==1)

    @cache
    def axes(x,y):
        low=isqrt(7*x*x)
        high=ceilroot(7*y*y)
        # The negative orientation is always admissible for an isolated axis.
        one=single(-high,-low)
        if low>3*h:
            return None,one
        top=min(high,3*h)
        return pair(low,top),min(one,single(low,top))

    def adequate(lo,hi,parity):
        # Enumerate by counts of empty positions and singletons.
        d={(0,0):0}
        for x,y in zip(lo,hi):
            both,one=axes(x,y)
            new={}
            for (p,q),v in d.items():
                for key,w in (((p,q),both),((p+1,q),0),((p,q+1),one)):
                    if w is None or key[0]>t or key[1]>a-2*t:
                        continue
                    if key not in new or new[key]>v+w:
                        new[key]=v+w
            d=new
        if (t,a-2*t) not in d:
            return True
        total=d[t,a-2*t]
        # Sign costs are nonnegative on the feasible domain.
        if total>goal:
            return True
        lower,upper=[0],[0]
        for l,r in zip(lo,hi):
            lower=[z+l for z in lower]+[z-r for z in lower]
            upper=[z+r for z in upper]+[z-l for z in upper]
        penalties=sorted(max(0,sign(max(-7*h,lower[j]),min(upper[j],3*h)))
                         for j in MASKS[parity] if lower[j]<=3*h and upper[j]>=-7*h)
        return len(penalties)<64-m or total+sum(penalties[:64-m])>goal

    count=[0,0]
    def visit(lo,hi,parity):
        if not tighten(lo,hi,h):
            count[0]+=1
            return
        if adequate(lo,hi,parity):
            count[1]+=1
            return
        j=max(range(7),key=lambda i:hi[i]-lo[i])
        if hi[j]-lo[j]<=1:
            raise ArithmeticError(('unresolved',m,a,t,parity,lo,hi))
        mid=(lo[j]+hi[j])//2
        left,right=hi.copy(),lo.copy()
        left[j]=right[j]=mid
        visit(lo.copy(),left,parity)
        visit(right,hi.copy(),parity)
    for parity in range(2):
        lo=[h]+[0]*6
        hi=[ceilroot(7*h*h)]*(a-t)+[ceilroot((9*h*h+6)//7)]*(7-a+t)
        visit(lo,hi,parity)
    print('retained signs and axes',64-m,14-a,'empty positions',t,
          'goal',goal,'empty and accepted boxes',count,flush=True)
    return goal,*count


def run():
    counts={(16,1,0):(1956224,615,9081),
            (14,2,0):(2141587,421,24974),
            (14,2,1):(2514177,200,2682),
            (11,3,0):(2690108,554,22744),
            (11,3,1):(3218284,787,33457)}
    for spec,expected in counts.items():
        if verify(*spec)!=expected:
            raise ArithmeticError(('weighted tree',spec))


if __name__=='__main__':
    run()
