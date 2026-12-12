"""Discriminating tests for the certificate readers and repair routine."""
import io
import sys
import unittest
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from unittest.mock import mock_open, patch

ROOT=Path(__file__).resolve().parents[1]
sys.path[:0]=[str(ROOT),str(ROOT/'src')]
from check import inspect, enclosure
from quadratic import verify_rows
import fan
from repair import parse, complete, show
from build import hemicube, axes
from curve import capacity


def read(s,d=2,n=2,tol=None):
    with patch('builtins.open',mock_open(read_data=s)):
        return inspect('in-memory',d,n,tol)


class Check(unittest.TestCase):
    def test_antipodes(self):
        self.assertEqual(read('1,0\n-7,0\n')[0],-1)
        self.assertEqual(enclosure(-1),(Q(-1),Q(-1)))

    def test_scaled_duplicates(self):
        with self.assertRaisesRegex(ValueError,'duplicate'):
            read('1,2\n0.5,1\n')

    def test_zero_shape_missing(self):
        for s in ('0,0\n1,0\n','1,0\n0,0,1\n','1,0\n','NaN,0\n1,1\n'):
            with self.assertRaises(ValueError):
                read(s)

    def test_exact_not_float(self):
        key=read('1,0\n1,0.00000000000000000000000001\n')[0]
        self.assertLess(key,1)
        lo,hi=enclosure(key,56)
        self.assertLessEqual(lo*lo,key)
        self.assertGreaterEqual(hi*hi,key)

    def test_norm_tolerance(self):
        with self.assertRaisesRegex(ValueError,'squared norm'):
            read('2,0\n0,1\n',tol=Q('1e-9'))
        self.assertEqual(read('3,4\n4,-3\n')[0],0)

    def test_quadratic(self):
        self.assertEqual(verify_rows(['1,0','1,0:1'],2,2,3,1,4),[(1,2)])
        for rows in (['1,0','-1,0:1'],['1,0','1,1'],['1,1','0:1,0:1']):
            with self.assertRaises(ValueError):
                verify_rows(rows,2,2,3,1,4)

    def test_orientation(self):
        rows=[(1,0),(0,1),(-1,0),(0,-1)]
        fantext='1 2\n1 4\n2 3\n3 4\n'
        with patch.object(fan.gzip,'open',return_value=io.StringIO(fantext)):
            self.assertEqual(fan.verify(rows,'-')[:4],(4,4,Q(1,2),Q(1,2)))
        for data in (fantext[:-4],fantext+'3 4\n','1 3\n',''):
            with patch.object(fan.gzip,'open',return_value=io.StringIO(data)):
                with self.assertRaises(ValueError):
                    fan.verify(rows,'-')


class Repair(unittest.TestCase):
    def test_public_model(self):
        rows,d=parse(ROOT/'data/base7.csv')
        with self.assertRaisesRegex(ValueError,'capacity 78'):
            complete(rows,d,80,'axes')
        restored,_,moved=complete(rows[:-2],7,78)
        self.assertEqual(set(restored),set(rows))
        self.assertEqual(moved,0)

    def test_other_angle(self):
        rows,d=parse(ROOT/'data/orbit7-78.csv')
        restored,_,moved=complete(rows,d,80)
        self.assertEqual(show(restored),(ROOT/'data/orbit7-80.csv').read_text())
        self.assertEqual(moved,0)

    def test_insufficient_contact(self):
        with self.assertRaisesRegex(ValueError,'stricter|more strongly'):
            complete([tuple(x) for x in axes(7)],7,15)

    def test_eight(self):
        rows,d=parse(ROOT/'data/base8.csv')
        with self.assertRaisesRegex(ValueError,'direct capacity 144'):
            complete(rows,d,146)
        for n in (145,146,147,150,152,156,164,190,211,239,240):
            filled,D,moved=complete(rows,d,n,'axes')
            self.assertEqual(len(filled),n)
            expected=next(r for r in range(17)
                          if 144-r+max(2*r,r*(r-1)//2-max(0,r-8))>=n)
            self.assertEqual(moved,expected)
            if n in (146,150,240):
                verify_rows(show(filled).splitlines(),n,d,D,1,4)

    def test_sixteen(self):
        base,d=parse(ROOT/'data/core16.csv')
        rows,_,moved=complete(base,d,1056)
        self.assertEqual(show(rows),(ROOT/'data/axes16.csv').read_text())
        self.assertEqual(moved,0)
        with self.assertRaisesRegex(ValueError,'1056'):
            complete(rows,d,1057)


if __name__=='__main__':
    unittest.main()
