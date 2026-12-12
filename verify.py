#!/usr/bin/env python3
"""Offline verification. Optional public-reference checks use supplied local files."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'src'))
from check import inspect, enclosure, decimal
from algebraic import require
import curve, erasures, exact80, fan, global_bound, hyperplanes, incidence
import materialize, orthants, printed, quadratic, references, rigidity, transition, trials


def verify_coordinates():
    data=ROOT/'data'
    fixed={
        'base6':(6,44,Q(1,6),192),
        'base7':(7,78,Q(9,49),672),
        'base8':(8,144,Q(1,4),1792),
        'roots8':(8,240,Q(1,4),6720),
        'core16':(16,1024,Q(9,49),59904),
        'axes16':(16,1056,Q(9,49),59904),
        'triples16':(16,1280,Q(4,21),33792),
    }
    for name,(d,n,q,c) in fixed.items():
        x,h,p=inspect(data/(name+'.csv'),d,n)
        require((x,h)==(q,c),name)
        print(name,n,'distinct, signed square',x,h,'contacts',flush=True)
    for name,params in quadratic.CASES.items():
        edges=quadratic.check(data/(name+'.csv'),*params)
        print(name,params[0],'distinct, exact bound attained on',len(edges),'pairs')
    decimals={'candidate7-80':(80,'0.452543809122'),
              'insert7-80':(80,'0.452680759675'),
              'released7-80':(80,'0.453887992064'),
              'layer-search7-80':(80,'0.452680759675'),
              'orbit7-81':(81,'0.454607956688')}
    for n in (68,78,80):
        decimals[f'orbit7-{n}']=(n,'0.452543809122')
    for name,(n,upper) in decimals.items():
        file=data/(name+'.csv')
        q,count,pair=inspect(file,7,n,Q('1e-28' if name.startswith('orbit') else '1e-14'))
        require((Q(upper)-Q('1e-12'))**2<q<Q(upper)**2,name)
        if name in ('orbit7-68','orbit7-78','orbit7-80'):
            require(count==32 and pair==(17,57),'decimal maxima')
            require(Q('0.45254380912131574860034674650064571754')**2<q
                    <(Q('0.45254380912131574860034674650064571753')+Q('4e-33'))**2,
                    'transfer to decimal file')
        print(name,n,'distinct, maximum in',*(decimal(t) for t in enclosure(q)))
    require({f.stem for f in data.glob('*.csv')}==
            set(fixed)|set(decimals)|set(quadratic.CASES),'unchecked coordinate list')
    exact80.check(data/'orbit7-80.csv')


def run_fan(file,name,nudge,counts,interval):
    b,eps=fan.nudge(fan.readpoints(file),nudge)
    n,r,low,high,pair=fan.verify(b,ROOT/'data/fans'/(name+'.gz'))
    lo=Q(fan.grid(low))-eps
    hi=Q(fan.grid(high,True))+eps
    require((n,r)==counts and Q(interval[0])<lo<=hi<Q(interval[1]),name)
    print(name,n,'cones,',r,'ridges, insertion interval',
          fan.grid(lo*lo),fan.grid(hi*hi,True),flush=True)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument('--references',type=Path,help='also verify local copies of the public files')
    a=p.parse_args()
    suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'))
    if not unittest.TextTestRunner(verbosity=1).run(suite).wasSuccessful():
        raise SystemExit("adversarial controls failed")
    verify_coordinates()
    trials.run()
    orthants.run()
    incidence.run()
    printed.verify()
    curve.audit()
    erasures.verify()
    hyperplanes.run()
    global_bound.run()
    materialize.run()
    x,X,Z,edges=rigidity.core()
    radius=rigidity.stress(x,Z,edges)
    rigidity.rigidity(Z,edges)
    require(radius>Q(1,4000),'local bound')
    v,w=transition.geometry(x)
    transition.insertion(Z,v,w)
    transition.analyze(Z,v,w,False,ROOT/'data/fans')
    print('Certified the algebraic code, local bound and sharp transition.',flush=True)
    run_fan(ROOT/'data/orbit7-80.csv','orbit7-80',7,(10206,35721),
            ('0.47787155','0.47787197'))
    run_fan(ROOT/'data/candidate7-80.csv','candidate7-80',7,(10144,35504),
            ('0.47787322','0.47787363'))
    if a.references:
        references.verify(a.references)
        run_fan(a.references/'live-7-79.csv','live-7-79',7,(10230,35805),
                ('0.47633418','0.47633460'))
        run_fan(a.references/'live-7-80.csv','live-7-80',0,(10068,35238),
                ('0.47508855','0.47508856'))
    print('PASS')


if __name__=='__main__':
    main()
