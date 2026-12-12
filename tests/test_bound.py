"""Negative controls and a feasible instance for the three-point proof."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
import threepoint as proof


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
