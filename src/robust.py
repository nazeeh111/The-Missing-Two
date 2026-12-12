"""Check positive displacement radii by independent rational chamber cuts."""
from fractions import Fraction as Q
import erasures as e

T=(1,1,1,1,0,0,0)
F=(3,3,1,1,1,1,-1)
B=(2,3,2,2,2,2,-2)
C=(3,2,2,2,2,2,-2)
U=(1,1,1,1,1,1,-1)
TESTS={'0':'X','*':'X','67':'X','57':'X','47':'X',
       '56':'T1','56.47':'T1','37':'F1 B5 U6','46':'T1',
       '56.37':'T1|F1 T1|B5','27':'C5 U6',
       '46.37':'T1|F1 T1|B5','56.27':'C5','17':'U6'}
CAPS={'T':T,'F':F,'B':B,'C':C,'U':U}


def check_face():
    # A face of 16 missing words with all 48 others within 1/2500.
    def good(ok):
        if not ok:
            raise ArithmeticError('face perturbation bound')
    h=Q('1.6')
    R=3+Q(7,2500)
    ends=[(h,Q('2.2')),(Q('2.41'),Q('1.28'))]
    for t,s in ends:
        good(s*s<14-2*t*t-2*(R-t)**2)
        for p,q in ends:
            good(R*(t+p-R)+s*q/2>3)
    good(R*(Q('4.01')-R)>3)
    v=Q('2.61')
    good((R-v)**2<7-v*v and (h*v-3)**2>(7-h*h)*(7-v*v))
    L=[(Q(0),Q('1.995')),(Q('1.2'),Q('2.7')),(Q('1.4'),Q('2.625')),(h,Q('2.735'))]
    def lower(d):
        r=R-d
        return 14-d*d-2*(r*r if r<=h else max(h*h+(r-h)**2,5*r*r/9))
    for d,v in [(h,Q('2.735')),(R,Q('2.23'))]:
        good(lower(d)>v*v and (5*v+3*d)**2>340)
    for (a,b),(u,v) in zip(L,L[1:]):
        for d in [a,u,R-h,R-3*h/2]:
            if a<=d<=u:
                good(lower(d)>(b+(v-b)*(d-a)/(u-a))**2)
    for i,(d,s) in enumerate(L):
        good(s>=Q('1.995')+2*d/5)
        good(Q(10,3)*(Q('1.995')+2*d/5)-h*d>6)
        for j,(p,q) in enumerate(L):
            if i and j:
                good(s*q+d*p>=Q('8.73'))
            c=Q('0.202') if min(i,j)<=1 else Q('0.28')
            good(c*c*(14-s*s-d*d)*(14-q*q-p*p)>max(0,6-s*q+d*p)**2)
    good(272*Q('0.002')*Q('0.802')**2+8*Q('0.08')*Q('0.88')**2<1<Q(16*17,125))


def displacement(k,eps,rho):
    r=Q(3)+7*eps
    threshold=7-7*rho*rho/2
    def plane(i,sgn):
        return tuple(sgn*r.denominator*t for t in e.C[i])+(-sgn*r.numerator,)
    largest=Q(0)
    checks=0
    names=set()
    for name,m in e.ideals(k):
        if name=='45' and k==7:
            # All seven vacancies would lie on the face just handled.
            continue
        names.add(name)
        v=e.simplex()
        for i in e.frontier(m):
            v=e.cut(v,plane(i,1),1<<(8+i))
        for i in sorted(m):
            if not e.BELOW[i]&m:
                v=e.cut(v,plane(i,-1),1<<(8+i))
        v=e.cut(v,tuple(threshold.denominator*t for t in e.C[0])+
                (-threshold.numerator,),1<<90)
        for claim in TESTS[name].split():
            w=v
            if claim!='X':
                for j,t in enumerate(claim.split('|')):
                    w=e.cap_cut(w,CAPS[t[0]],int(t[1:]),j)
            for u in w:
                y=tuple(e.dot(u[:-1],x) for x in zip(*e.RAYS))
                z=Q(e.dot(y,y),u[-1]**2)
                if z>=7:
                    raise ArithmeticError((name,claim,z))
                largest=max(largest,z)
            checks+=1
    if k==7 and names!=set(TESTS):
        raise ArithmeticError('incomplete upper sets')
    print('At most',k,'signs outside',eps,checks,'cuts, largest squared norm',largest,flush=True)
    return checks,largest


def run():
    check_face()
    cases=[(3,Q(1,50),Q(1,10),4,Q(2237837,320000)),
           (5,Q(1,200),Q(2,25),10,Q(174926101,25000000)),
           (7,Q(1,2500),Q(1,200),19,Q(11199990529,1600000000))]
    for k,eps,rho,count,maximum in cases:
        if displacement(k,eps,rho)!=(count,maximum):
            raise ArithmeticError('displacement table')


if __name__=='__main__':
    run()
