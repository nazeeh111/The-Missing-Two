"""Test the real-to-binary reduction and its sharp boundary examples."""
import sys
from fractions import Fraction as Q
from pathlib import Path
import unittest
from unittest.mock import mock_open,patch
from math import gcd

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'src')]
from build import axes
import cube
from repair import complete,parse,show
from edits import Search
import frames


def check_pairs(xs,limit):
    for i,x in enumerate(xs):
        for y in xs[:i]:
            p=sum(a*b for a,b in zip(x,y,strict=True))
            if p>0:
                if p*p*limit.denominator>limit.numerator*sum(a*a for a in x)*sum(b*b for b in y):
                    raise AssertionError('pair exceeds active squared cosine')


def binary_census(S):
    # Independent check of every possible even half of a five-bit solution.
    # Any subset of the remaining odd vertices then works.
    left=[i for i in range(32) if i.bit_count()%2==0]
    right=sorted(set(range(32))-set(left))
    masks=[sum(1<<j for j,y in enumerate(right) if (x^y).bit_count()==1) for x in left]
    lold=sum(1<<i for i,x in enumerate(left) if x in S)
    rold=sum(1<<i for i,x in enumerate(right) if x in S)
    cost={n:99 for n in range(len(S)+1,17)}
    available=[0xffff]*65536
    for w in range(65536):
        if w:
            available[w]=available[w&(w-1)] & ~masks[(w&-w).bit_length()-1]
        low=w.bit_count()
        high=low+available[w].bit_count()
        first=(w&lold).bit_count()
        rest=(available[w]&rold).bit_count()
        for n in range(max(len(S)+1,low),high+1):
            cost[n]=min(cost[n],len(S)-first-min(n-low,rest))
    return cost


class Cube(unittest.TestCase):
    def test_exhaustive_five(self):
        for S in ({1,2,12,20},{0,7,11,12,19,20,24,31}):
            for n,k in binary_census(S).items():
                words,cost=cube.repair_words(5,S,n,True)
                self.assertEqual((len(words),len(S-words),cost),(n,k,k))
                if cost:
                    with self.assertRaisesRegex(ValueError,'direct capacity'):
                        cube.repair_words(5,S,n,False)
                check_pairs(cube.rows(words,5),Q(1,5))

    def test_six(self):
        rows=cube.rows({1,2,12,20},6)
        full,_,cost=complete(rows,6,44,'axes')
        self.assertEqual((len(full),cost),(44,2))
        self.assertTrue(set(map(tuple,axes(6)))<=set(full))
        check_pairs(full,Q(1,6))
        with self.assertRaisesRegex(ValueError,'one-bit'):
            complete(cube.rows({1,0},6),6,44,'axes')

    def test_matching(self):
        S={1,2,12,20}
        selected,edges=cube.maximum(7,S)
        self.assertEqual((len(selected),len(edges)),(54,50))
        with self.assertRaises(ArithmeticError):
            cube.certify(7,S,selected,edges[:-1])
        with self.assertRaises(ArithmeticError):
            cube.certify(7,S,selected,edges[:-1]+edges[:1])
        with self.assertRaises(ArithmeticError):
            cube.certify(7,S,selected-{1},edges)
        old,d=parse(ROOT/'data/cube7-18.csv')
        for n,k in ((68,0),(69,1),(72,1),(73,2),(78,2)):
            completed,_,actual=complete(old,d,n,'axes')
            self.assertEqual((len(completed),actual),(n,k))
            check_pairs(completed,Q(9,49))
        with self.assertRaisesRegex(ValueError,'capacity 68'):
            complete(old,d,69)

    def test_stars(self):
        old,d=parse(ROOT/'data/stars7-36.csv')
        centers=sorted(cube.digit(x) for x in old if all(x) and x.count(-1)%2)
        self.assertEqual(len(centers),7)
        for k in range(1,8):
            S=cube.sparse(d,centers[:k])
            self.assertEqual(len(S),64-6*k)
            self.assertFalse(cube.residual(d,S))
            for g in range(1,6*k+1):
                words,cost=cube.repair_words(d,S,len(S)+g,True)
                self.assertEqual(len(words),len(S)+g)
                self.assertEqual(cost,(g+5)//6)
                self.assertEqual(len(S-words),cost)
                self.assertFalse(any(v^(1<<j) in words for v in words for j in range(d)))

    def test_boundary(self):
        old,d=parse(ROOT/'data/zero7-72.csv')
        with self.assertRaisesRegex(ValueError,'capacity 72'):
            complete(old,d,73)
        for n in range(73,79):
            new,_,cost=complete(old,d,n,'axes')
            self.assertEqual(len(set(old)-set(new)),1)
            self.assertEqual(cost,1)
            check_pairs(new,Q(9,49))
        self.assertEqual(set(new),set(parse(ROOT/'data/base7.csv')[0]))
        with self.assertRaisesRegex(ValueError,'zero direction'):
            complete(old[:-1]+[(0,)*7],d,73,'axes')
        with self.assertRaisesRegex(ValueError,'zero direction'):
            cube.solve(old[:-1]+[(0,)*7],d,73,True)
        with self.assertRaisesRegex(ValueError,'violates'):
            complete(old[:-1]+[(0,0,1,1,1,1,1)],d,78,'axes')

    def test_files(self):
        for key,points in cube.examples().items():
            self.assertEqual((ROOT/'data'/(key+'.csv')).read_text(),show(points))


def rotate(points):
    # A scaled Householder reflection, followed by primitive normalization.
    v=(1,2,-3,4,5,6,-7)
    for row in reversed(points):
        p=sum(a*b for a,b in zip(v,row))
        z=[70*a-p*b for a,b in zip(row,v)]
        yield tuple(t//gcd(*z) for t in z)


class Frames(unittest.TestCase):
    def test_transported(self):
        pts,d=parse(ROOT/'data/cube7-18.csv')
        old=list(rotate(pts))
        basis=frames.find(old)
        self.assertIsNotNone(basis)
        self.assertGreater(len({frames.dot(x,x) for x in basis}),1)
        with self.assertRaisesRegex(ValueError,'capacity 68'):
            complete(old,d,69)
        for n,k in ((68,0),(69,1),(73,2),(78,2)):
            out,_,cost=complete(old,d,n,'axes')
            self.assertEqual((len(out),len(set(old)-set(out)),cost),(n,k,k))
            check_pairs(out,Q(9,49))
            self.assertTrue(frames.directions(basis)<=set(out))

    def test_unrestricted_obstruction(self):
        for name in ('base7','cube7-18','zero7-72','stars7-36'):
            pts,d=parse(ROOT/('data/'+name+'.csv'))
            old=list(rotate(pts))
            text=show([tuple(i*a for a in row) for i,row in enumerate(old,1)])
            with patch.object(Path,'read_text',return_value=text),patch('builtins.open',mock_open(read_data=text)):
                if name=='base7':
                    self.assertIsNone(frames.find(old[2:]))
                    stop=Search('file.csv',80,11,1)
                    self.assertEqual(stop.solve(),('excluded',None))
                    self.assertIn('12 losses',stop.certificate)
                    go=Search('file.csv',80,12,1)
                    self.assertEqual(go.solve(),('undecided',None))
                    tight=Search('file.csv',79,20,1,pinned=range(15,70))
                    self.assertEqual(tight.solve(),('excluded',None))
                    self.assertIn('Pinned signs',tight.certificate)
                    loose=Search('file.csv',85,78,1)
                    self.assertEqual(loose.solve(),('excluded',None))
                    self.assertIn('84',loose.certificate)
                else:
                    n={'cube7-18':69,'zero7-72':73,'stars7-36':37}[name]
                    direct=Search('file.csv',n,0,1)
                    self.assertEqual(direct.solve(),('excluded',None))
                    self.assertIsNotNone(direct.certificate)

    def test_disconnected_vacancies(self):
        # Fixed four-bit patterns differ in all four bits.
        free={x for x in range(128) if x.bit_count()%2==0 and (x&15) in (0,15)}
        even={x for x in range(128) if x.bit_count()%2==0}
        self.assertEqual(sorted(map(len,frames.components(free))),[4,4])
        # Fix three bits, separating the two faces by at least three flips.
        free={x for x in even if (x&7) in (0,7)}
        self.assertEqual(sorted(map(len,frames.components(free))),[8,8])
        self.assertIsNone(frames.needed(even,even-free,0))
        self.assertEqual(frames.needed(even,set(),0),11)
        connected={0,3,5,6,9,10,12,15,17,18}
        self.assertIsNone(frames.needed(even,even-connected,0))
        self.assertEqual(frames.needed(even-{3,5},set(),0),9)
        self.assertEqual(frames.needed(even-{3,5},set(),1),0)


if __name__=='__main__':
    unittest.main()
