"""The 48-sign test with and without a visible coordinate frame."""
from fractions import Fraction as Q
from itertools import combinations,product
from math import gcd
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'src')]
from edits import Search
import face16 as face
from repair import complete, show
from frames import exclusion, needed


def rotate(old):
    # Rational orthogonal reflection with seven unequal column contents.
    v=(-1,1,2,2,-3,5,7)
    for row in old[::-1]:
        p=2*sum(a*b for a,b in zip(row,v))
        w=[sum(a*a for a in v)*x-p*t for x,t in zip(row,v)]
        yield tuple(t//gcd(*w) for t in w)


class Slice(unittest.TestCase):
    def test_rational_boundary(self):
        for L,loss in [(30,1),(44,1),(Q('44.23790'),1),(Q('44.23791'),0),
                       (45,0),(10**30,0)]:
            x=face.example(L)
            self.assertEqual(len(face.blockers(x,face.SIGNS)),loss)
            if loss:
                with self.assertRaisesRegex(ValueError,'1 changes'):
                    complete(x,7,78)
                r,_,n=complete(x,7,77)
                self.assertEqual((r[:49],n),(x,0))
            answer,_,cost=complete(x,7,78,'axes')
            self.assertEqual((len(answer),cost,len(set(x)-set(answer))),(78,loss,loss))
            self.assertTrue(set(face.SIGNS)<=set(answer))
            with self.assertRaisesRegex(ValueError,'capacity 78'):
                complete(x,7,79,'axes')
        with self.assertRaises(ValueError):
            face.example(29)

    def test_multiple_blockers(self):
        x=face.example(30)+[(1,30,1,1,1,1,1)]
        result,_,cost=complete(x,7,78,'axes')
        self.assertEqual((cost,set(result)),(2,set(face.SIGNS+face.AXES)))
        self.assertIn('2 changes',exclusion(x,Q(9,49),78,1,(1<<48)-1))
        self.assertIsNone(exclusion(x,Q(9,49),78,2,(1<<48)-1))
        self.assertIn('fixed direction',exclusion(x,Q(9,49),78,2,(1<<49)-1))

    def test_all_faces(self):
        for parity,signs in enumerate(face.PARITIES):
            words={p for p in range(128) if p.bit_count()%2==parity}
            for i,j in combinations(range(7),2):
                for a,b in product((-1,1),repeat=2):
                    kept=[p for p in signs if (p[i],p[j])!=(a,b)]
                    self.assertEqual(len(kept),48)
                    self.assertEqual(face.family(kept),signs)
                    self.assertIsNone(face.family(kept[1:]))
                    pins={p for p in words if ((p>>i)&1,(p>>j)&1)!=(int(a<0),int(b<0))}
                    self.assertIsNone(needed(words,pins,parity))

    def test_hidden_frame(self):
        for x in [face.example(30),list(map(face.opposite,face.example(45)))]:
            y=list(rotate(x))
            found=face.recognize(y)
            self.assertIsNotNone(found)
            basis,signs=found
            self.assertEqual(len({face.dot(p,p) for p in basis}),1)
            self.assertTrue(set(face.STANDARD).isdisjoint(basis))
            expected,_,cost=complete(x,7,78,'axes')
            actual,_,moved=complete(y,7,78,'axes')
            self.assertEqual((moved,set(actual)),(cost,set(rotate(expected))))
            self.assertTrue(all(not face.conflict(u,v) for u,v in combinations(actual,2)))
            self.assertIn('capacity 78',exclusion(y,Q(9,49),79,0,0))
            self.assertEqual(bool(exclusion(y,Q(9,49),78,0,0)),bool(cost))

    def test_controls(self):
        old=face.example(30)
        with self.assertRaisesRegex(ValueError,'violates'):
            complete(old+[(1,)*7],7,78)
        self.assertIsNone(face.recognize(old[1:]))
        self.assertIsNone(exclusion(old,Q('0.43')**2,79,0,0))
        self.assertIsNone(exclusion(old,Q(9,49),79,1,0))
        self.assertIsNone(exclusion(old,Q(9,49),77,0,0))

    def test_driver(self):
        for name,rows in face.examples().items():
            self.assertEqual(show(rows),(ROOT/'data'/(name+'.csv')).read_text())
        before=ROOT/'data/face7-49.csv'
        q=Search(before,78,0,1)
        self.assertEqual(q.solve(),('excluded',None))
        self.assertIn('forced',q.certificate)
        q=Search(before,78,1)
        status,rows=q.solve(pool=ROOT/'data/base7.csv')
        self.assertEqual((status,set(rows)),('repaired',set(face.SIGNS+face.AXES)))


if __name__=='__main__':
    unittest.main()
