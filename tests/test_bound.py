"""Negative controls and a feasible instance for the three-point proof."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import threepoint as proof
import thresholds
from frames import exclusion


class ThreePoint(unittest.TestCase):
    def test_exact_psd_guard(self):
        proof.positive([[1,1],[1,2]])
        for r in ([[1,1],[1,1]],[[2,3],[3,4]],[[-1]]):
            with self.assertRaises(ArithmeticError):
                proof.positive(r)

    def test_open_lambda_interval(self):
        self.assertTrue(proof.negative([-1,1],[1,-2]))
        self.assertTrue(proof.negative([0,0],[-1,-2]))
        self.assertFalse(proof.negative([-1,1],[1,-1]))
        self.assertFalse(proof.negative([0],[0]))
        self.assertFalse(proof.negative([5],[1]))

    def test_elevated_majorant(self):
        for d in (2,3,9,13):
            values=[(-1)**j*(j*j+7) for j in range(2*d+1)]
            out=proof.majorant(values,proof.transfer(d))
            for i in range(2*d+1):
                num=sum(comb(d,j)*comb(d,i-j)*v for j,v in enumerate(out)
                        if 0<=i-j<=d)
                self.assertGreaterEqual(num,values[i]*comb(2*d,i))

    def test_bisection(self):
        lower,upper=proof.split([0,0,1],2)
        self.assertEqual(lower,[0,0,1])
        self.assertEqual(upper,[1,2,4])

    def test_constant_is_not_a_certificate(self):
        # Strict negativity must fail on the box containing (0,0,0).
        a=[1]*27
        with self.assertRaises(ArithmeticError):
            proof.audit(a,a,2)

    def test_thresholds(self):
        for n,(s,_,_) in thresholds.CASES.items():
            self.assertIn(str(n),exclusion([],s*s,n,0,0))
            self.assertIsNone(exclusion([],s*s+Q(1,10**20),n,0,0))
        with self.assertRaises(ValueError):
            thresholds.verify(proof.DEFAULT,80)

    def test_domain(self):
        obj={(0,0,0):1,(1,4,1):-3,(0,3,0):9,(0,0,5):7}
        def at(p,x,y,z):
            return sum(v*x**i*y**j*z**k for (i,j,k),v in p.items())
        for s,_,_ in thresholds.CASES.values():
            L=Q(7,10)*(1+s)
            self.assertEqual(Q(10,7)*L-1,s)
            p=thresholds.scale(obj,L,7)
            for x,y,z in ((1,0,1),(1,1,1),(Q(4,5),Q(3,7),Q(1,17))):
                self.assertEqual(at(p,x,y,z),L.denominator**7*at(obj,L*x,L*y,L*z))
        for L,d in ((Q(-1),7),(Q(0),7),(Q(2),7),(Q(1),5)):
            with self.assertRaises(ValueError):
                thresholds.scale(obj,L,d)

    def test_polynomial_on_infeasible_corner(self):
        N,m,f,blocks=proof.read(proof.DEFAULT)
        S,G,D=proof.polynomial(N,m,f,blocks)
        def at(q,x):
            return sum(a*x**sum(t) for t,a in q.items())
        self.assertLess(at(G,0),0)
        self.assertGreater(at(G,1),0)
        self.assertLess(at(S,1),0)
        # The parameter x=7/10 corresponds to three orthogonal vectors.
        self.assertEqual(at(G,Q(7,10)),343)
        self.assertLess(at(S,Q(7,10)),0)
        self.assertGreater(D,0)


if __name__=='__main__':
    unittest.main()
