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
        for i in range(-70,71):
            t=Q(i,70)
            val=(7*t-3)*(98*t*t-210*t+137)*(1372*t**3+1764*t*t+637*t+60)**2
            self.assertEqual(r.g(7*t),-val/16739727)
            self.assertEqual(1+sum(z*(7*t)**j for row in r.K.values()
                                   for j,z in enumerate(row)),-r.g(7*t))
            if i<=30:
                self.assertGreaterEqual(r.g(7*t),0)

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
        h=32
        sign,pair,one=r.costs(h)
        for i in range(-7*h,7*h,7):
            for j in range(i,7*h+1,19):
                z=Q(3*i+2*j,5*h)
                self.assertLessEqual(sign(i,j),10**6*r.g(z))
                self.assertLessEqual(pair(i,j),10**6*r.W*(r.g(z)+r.g(-z)))
                v=-r.W-sum(r.WEIGHT[k]*sum(p*z**l for l,p in enumerate(r.K[k])) for k in r.DEG)
                self.assertLessEqual(one(i,j),10**6*v)
        with self.assertRaises(ValueError):
            r.threshold(11,3,2)
        with self.assertRaisesRegex(ArithmeticError,'unresolved'):
            r.verify(11,3,0,h=8)

    def test_thresholds(self):
        for spec,approx in [((11,3,0),'2.06931438'),((11,3,1),'2.47560337'),
                            ((14,2,1),'1.93398283'),((16,1,0),'1.50478782')]:
            target=r.threshold(*spec)/r.W
            self.assertLess(abs(Q(approx)-target),Q('0.00000001'))

    def test_pinned_costs(self):
        signs={x for x in range(128) if x.bit_count()%2==0}
        for fixed,n,expected in ((0,79,12),(0,80,15),(10,80,15),(11,80,15),
                                 (12,80,17),(13,80,18),(14,80,None)):
            self.assertEqual(frames.losses(signs,set(),14,fixed,n),expected)
        self.assertIsNone(frames.losses(signs,signs,14,0,80))

    def test_six_lines_suffice(self):
        # Keep a spread of sign words rather than a two-coordinate face.
        signs=SIGNS[::2]+SIGNS[1::2]
        for n,b in ((48,13),(50,12),(53,11)):
            old=list(rotated(signs[:n]+AXES[-b:]))
            self.assertIsNone(frames.find(old))
            basis=frames.partial(old)
            self.assertIsNotNone(basis)
            self.assertEqual(len(frames.directions(basis)&set(old)),b)
            self.assertIsNotNone(frames.exclusion(old,Q(9,49),80,0,0))
            self.assertIsNone(frames.exclusion(old,Q(9,49),80,len(old),0))


if __name__=='__main__':
    unittest.main()
