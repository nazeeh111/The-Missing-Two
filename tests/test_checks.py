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
from edits import Search, read as directions
import blockers


def read(s,d=2,n=2,tol=None):
    with patch('builtins.open',mock_open(read_data=s)):
        return inspect('in-memory',d,n,tol)


class Check(unittest.TestCase):
    def test_standalone_rejects_malformed_public_code(self):
        from exact80 import check
        rows=(ROOT/'data/base7.csv').read_text().splitlines()
        for bad in (rows[1],'-1,1,1,1,1,1,1','0,0,0,0,0,0,0','NaN,1,1,1,1,1,1'):
            with self.subTest(bad=bad), patch.object(Path,'read_text',
                    return_value='\n'.join([bad]+rows[1:])):
                with self.assertRaises(ValueError):
                    check('input.csv',78)

    def test_table_rendering(self):
        from references import CANDIDATES,table_copy
        for n,name in CANDIDATES.items():
            data=(ROOT/'data'/(name+'.csv')).read_text()
            rows=[','.join(str(float(x)) for x in line.split(','))
                  for line in data.splitlines()]
            raw='\n'.join(rows).encode('ascii')
            self.assertTrue(table_copy(n,raw))
            self.assertFalse(table_copy(n,b'0,'+raw.split(b',',1)[1]))
            self.assertFalse(table_copy(n,b'not coordinates'))

    def test_antipodes(self):
        self.assertEqual(read('1,0\n-7,0\n')[0],-1)
        self.assertEqual(enclosure(-1),(Q(-1),Q(-1)))

    def test_signed_order_and_scaling(self):
        self.assertEqual(read('1,0\n-1,1\n-4,-4\n',n=3),(0,1,(2,3)))
        self.assertEqual(read('1,0\n-2,3\n-2,-3\n',n=3),(-Q(25,169),1,(2,3)))
        self.assertEqual(read('1,0\n3,4\n6,-8\n',n=3),(Q(9,25),2,(1,2)))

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

    def test_three_frames(self):
        rows,d=parse(ROOT/'data/cells7-78.csv')
        restored,D,moved=complete(rows,d,81)
        self.assertEqual(show(restored),(ROOT/'data/cells7-81.csv').read_text())
        self.assertEqual((D,moved),(1,0))
        # The isolated triangle has a stricter angle than the full template.
        all_rows,_=parse(ROOT/'data/cells7-81.csv')
        with self.assertRaisesRegex(ValueError,'stricter'):
            complete(all_rows[-3:],d,81)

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


class General(unittest.TestCase):
    def test_blocked(self):
        rows,d=parse(ROOT/'data/blocked7-76.csv')
        self.assertEqual(blockers.example(),rows)
        for target,cost in ((77,2),(78,4)):
            with self.assertRaisesRegex(ValueError,f'{cost} changes'):
                complete(rows,d,target)
            result,D,moved=complete(rows,d,target,'axes')
            self.assertEqual((moved,D),(cost,1))
            self.assertEqual(len(set(rows)-set(result)),cost)
            self.assertEqual(result,directions(ROOT/f'data/repair7-{target}.csv'))
        self.assertEqual(set(result),set(directions(ROOT/'data/base7.csv')))
        with self.assertRaisesRegex(ValueError,'capacity 78'):
            complete(rows,d,79,'axes')

    def test_patterns(self):
        H=blockers.SIGNS
        tetra=[p for p in H if p[:4]==(1,1,1,1)]
        odd=(1,1,1,1,1,1,-1)
        star=[p for p in H if blockers.dot(p,odd)==5]
        self.assertTrue(blockers.allowed(tetra[:3]))
        self.assertFalse(blockers.allowed(tetra))
        self.assertTrue(blockers.allowed(star[:4]))
        self.assertFalse(blockers.allowed(star[:5]))

    def test_arbitrary_cube(self):
        for d,n,k,level in ((2,6,2,6),(3,9,1,7)):
            source=ROOT/f'data/belt{d}.csv'
            search=Search(source,n,k-1)
            self.assertEqual(search.solve(),('excluded',None))
            self.assertEqual(search.trace[-1][0],level)
            search=Search(source,n,k)
            state,rows=search.solve()
            self.assertEqual(state,'repaired')
            self.assertEqual(search.trace[-1][0],3)
            self.assertEqual(rows,directions(ROOT/f'data/belt{d}-repaired.csv'))
            self.assertEqual(len(set(search.old)-set(rows)),k)
            frozen=Search(source,n,k,pinned=range(1,len(search.old)+1))
            self.assertEqual(frozen.solve(),('excluded',None))

    def test_iterable_pins(self):
        # With row 4 fixed no two-edit completion of this size exists.
        for want in ([4],iter([4]),map(int,['4']),[4,4]):
            q=Search(ROOT/'data/belt2.csv',6,2,pinned=want)
            self.assertEqual(q.pinned,8)
            self.assertEqual(q.solve(pool=ROOT/'data/belt2-repaired.csv'),('excluded',None))

    def test_equal_angle_pool(self):
        for name,n in (('orbit',80),('cells',81)):
            pool=ROOT/f'data/{name}7-{n}.csv'
            q=Search(ROOT/f'data/{name}7-78.csv',n,0)
            state,result=q.solve(pool=pool)
            self.assertEqual(state,'repaired')
            self.assertEqual(result,directions(pool))
            self.assertEqual(q.trace,[])

    def test_limit_is_inconclusive(self):
        for budget,depth in ((1,5),(12000,0)):
            q=Search(ROOT/'data/belt2.csv',6,1,budget)
            self.assertEqual(q.solve(depth),('undecided',None))
        with self.assertRaises(ValueError):
            Search(ROOT/'data/belt2.csv',6,1,pinned=[0])


if __name__=='__main__':
    unittest.main()
