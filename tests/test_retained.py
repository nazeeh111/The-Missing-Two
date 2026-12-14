"""Independent controls on the weighted bound and its movement interpretation."""
from fractions import Fraction as Q
from math import gcd
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'src')]
import retained as r
import frames
from blockers import SIGNS, AXES


def rotated(points):
    v=(2,-3,4,-5,6,-7,8)
    q=sum(t*t for t in v)
    for u in points:
        p=2*sum(a*b for a,b in zip(u,v))
        x=[q*a-p*b for a,b in zip(u,v)]
        yield tuple(t//gcd(*x) for t in x)


class Retained(unittest.TestCase):
    def test_polynomial(self):
        for line,(case,F) in zip(r.DATA.read_text().splitlines(),r.cases(),strict=True):
            a,b=(Q(int(z),10**6) for z in line.split()[4:6])
            K=F[0]
            def value(z):
                return 1+sum(r.evalpoly(p,z) for p in K.values())
            def raw(z):
                return (z-3)*(z-a)**2*(z-b)**2
            scale=value(7)/raw(7)
            self.assertGreater(scale,0)
            for z in (-7,-4,-2,0,2,3,a,b):
                self.assertEqual(value(z),scale*raw(z))
                self.assertLessEqual(value(z),0)

    def test_counts(self):
        from math import comb
        # Independently sum actual singleton coordinates, for both parities.
        for (_,m,a,t),F in r.cases():
            k=a-2*t
            for parity in (1,-1):
                scores=sorted(parity*sum(x[:k]) for x in SIGNS)
                self.assertEqual(r.imbalance(m,k),sum(scores[-m:]))
            self.assertEqual(r.four_pairs(m),2*((15*comb(m,2)+54)//55))
        # Check all integer branches of the eleven-word argument.
        for d in (8,9,10):
            for degree in range(1,8):
                disjoint=max((degree-2)*(d-degree),comb(d,2)-d*(degree-1))
                if (d,degree)==(9,4):
                    disjoint=max(disjoint,comb(9,2)-4*comb(4,2)-1)
                self.assertGreaterEqual(disjoint+(10-d)*(1+max(3,degree-3)),15)
            if d<10:
                for z in range(3):
                    for p in range(7):
                        q=d-z-p
                        if 0<=q<=6:
                            pairs=p*q+(1+z)*(max(0,p-3)+max(0,q-3))
                            self.assertGreaterEqual(pairs+(10-d)*(1+z),15)

    def test_printed_certificates(self):
        from printed import manuscript
        text=manuscript('retained.tex')
        rows=[]
        for line in text.splitlines():
            if line.startswith(('79&','80&')):
                rows.append(tuple(map(int,line.rstrip('\\').split('&'))))
        exclusions=[row for row in rows if len(row)==3]
        checks=[row for row in rows if len(row)==7]
        self.assertEqual(len(exclusions)+len(checks),len(rows))
        self.assertEqual(checks,[case+result for case,result in r.EXPECTED.items()])
        layouts=[(n,64-signs,14-axes,t) for n,signs,axes in exclusions
                 for t in range((14-axes)//2+1)]
        self.assertEqual(layouts,list(r.EXPECTED))
        for n in (79,80):
            costs=[64-signs+1 for target,signs,axes in exclusions if target==n]
            self.assertEqual(costs,[frames.sign_floor(i,n) for i in range(1,len(costs)+1)])
            self.assertIn(' or '.join(map(str,costs)) if n==79 else ','.join(map(str,costs)),
                          manuscript('repairs.tex'))

    def test_case_coverage(self):
        cases=[case for case,F in r.cases()]
        expected=[]
        for n in (79,80):
            for a in range(1,15):
                m=frames.sign_floor(a,n,False)-1
                if m>=11:
                    expected.extend((n,m,a,t) for t in range(a//2+1))
        self.assertEqual(cases,expected)
        for n,exact,near in ((79,14,11),(80,17,14)):
            for strict,minimum in ((True,exact),(False,near)):
                self.assertEqual(min(a+frames.sign_floor(a,n,strict)
                                     for a in range(1,15)),minimum)

    def test_interval_and_interior(self):
        # A minimum halfway between successive nodes. Endpoint sampling
        # without the curvature correction would give a false lower bound.
        p=[Q(1,4),Q(-1),Q(1)]
        a=r.Lower(p,1)
        self.assertEqual(a(0,1),0)
        for i in range(-8,9):
            for j in range(i,9):
                self.assertEqual(a(i,j),min(k*k-k for k in range(i,j+1))*10**6)
        for i,j in ((-9,-5),(1,0),(0,9)):
            with self.assertRaises(ValueError):
                a(i,j)

    def test_range_tables(self):
        h=16
        case,F=r.cases()[-2]
        polys=r.polynomials(F)
        for poly,table in zip(polys,r.arrays(F,h)):
            for i in range(-7*h,7*h,11):
                for j in range(i,7*h+1,17):
                    z=Q(3*i+2*j,5*h)
                    self.assertLessEqual(table(i,j),r.SCALE*r.evalpoly(poly,z))
        with self.assertRaisesRegex(ArithmeticError,'unresolved'):
            r.verify(case,F,h=8)
        with self.assertRaises(ValueError):
            r.run(rows=[0])

    def test_thresholds(self):
        for case,F in r.cases():
            goal,total,count=r.EXPECTED[case]
            self.assertEqual((r.threshold(case,F)*10**6)//1,goal)
        self.assertEqual(sum(a+b for _,a,b in r.EXPECTED.values()),5172562)

    def test_orbit_identity(self):
        # Direct products against the full parity class, evaluated at
        # x=y/sqrt(7), where y has rational entries and squared norm seven.
        for y in (SIGNS[0],(2,1,1,1,0,0,0),(-2,1,-1,0,0,1,0)):
            for signs in (SIGNS,[tuple(-z for z in p) for p in SIGNS]):
                for j in r.DEG:
                    lhs=sum(r.evalpoly(r.P[j],frames.dot(p,y)) for p in signs)
                    rhs=Q(0)
                    if j==4:
                        # P_4(sqrt(7)y_i) has even powers only.
                        rhs=-Q(128,49)*sum(sum(r.P[4][2*i]*7**i*t**(2*i)
                                               for i in range(3)) for t in y)
                    self.assertEqual(lhs,rhs)

    def test_near_signs(self):
        from near_example import rows
        from face16 import STANDARD,recognize
        from edits import Search,read
        old=read(ROOT/'data/near7-62.csv')
        self.assertEqual(old,rows())
        self.assertIsNone(recognize(old))
        self.assertIsNone(frames.partial(old))
        self.assertEqual(frames.near_counts(old,set(),STANDARD,14336)[0],[50,0,12])
        self.assertEqual(frames.near_counts(old,set(),STANDARD,20000)[0],[0,0,12])
        q=Search(ROOT/'data/near7-62.csv',80,0,1)
        self.assertEqual(q.solve(),('excluded',None))
        self.assertIn('1/14336',q.certificate)
        for size,cost in ((79,0),(80,2)):
            q=Search(ROOT/'data/near7-62.csv',size,cost,1)
            self.assertEqual(q.solve(),('undecided',None))

    def test_pinned_costs(self):
        signs={x for x in range(128) if x.bit_count()%2==0}
        for fixed,n,expected in ((0,79,14),(0,80,17),(10,80,17),(11,80,18),
                                 (12,80,20),(13,80,22),(14,80,None)):
            self.assertEqual(frames.losses(signs,set(),14,fixed,n),expected)
        self.assertIsNone(frames.losses(signs,signs,14,0,80))

    def test_weighted_loss_without_face_pins(self):
        # Pin only the axes. Losing one of the visible signs still leaves a
        # forbidden subset, while two losses clear this particular bound.
        signs=tuple(SIGNS[29*j%64] for j in range(64))
        for n,b in ((45,13),(48,12),(51,11),(53,10),(54,9)):
            old=list(rotated(signs[:n]+AXES[-b:]))
            pins=((1<<b)-1)<<n
            reason=frames.exclusion(old,Q(9,49),80,1,pins)
            self.assertIn('2 losses',reason)
            self.assertIsNone(frames.exclusion(old,Q(9,49),80,2,pins))
            self.assertIsNone(frames.exclusion(old,Q(9,49),79,1,pins))

    def test_hidden_axes_and_missing_pair(self):
        signs=tuple(SIGNS[29*j%64] for j in range(64))
        for n,b in ((48,0),(53,10)):
            old=list(rotated(signs[:n]+AXES[14-b:]))
            self.assertIsNone(frames.partial(old))
            basis=frames.partial(old,roots=True)
            self.assertIsNotNone(basis)
            self.assertEqual(sum(frames.word(x,basis) is not None for x in old),n)
            self.assertEqual(len(frames.directions(basis)&set(old)),b)
            if b:
                self.assertIsNotNone(frames.exclusion(old,Q(9,49),80,0,0))

    def test_approximate_face(self):
        from face16 import STANDARD
        words=[x for x in SIGNS if x[:2]!=(1,1)]
        d=20000
        a,b,c=d*d-1,d*2,d*d+1
        old=[(a*x-b*y,b*x+a*y,*(c*t for t in tail)) for x,y,*tail in words]
        self.assertIn('1/2500',frames.nearby(old,set(old),79,0,STANDARD))
        self.assertIsNone(frames.nearby(old,set(old[1:]),79,1,STANDARD))

    def test_six_lines_suffice(self):
        # Vacancies spread over many faces.
        signs=tuple(SIGNS[29*j%64] for j in range(64))
        for n,b in ((44,13),(47,12),(50,11)):
            old=list(rotated(signs[:n]+AXES[-b:]))
            self.assertIsNone(frames.find(old))
            basis=frames.partial(old)
            self.assertIsNotNone(basis)
            self.assertEqual(len(frames.directions(basis)&set(old)),b)
            self.assertIsNotNone(frames.exclusion(old,Q(9,49),80,0,0))
            self.assertIsNone(frames.exclusion(old,Q(9,49),80,len(old),0))


if __name__=='__main__':
    unittest.main()
