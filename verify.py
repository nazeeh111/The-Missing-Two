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
import gridcheck, threepoint, ten, face16, thresholds, retained, robust
import block_group, cells81, completion81, controls, followup, symmetry81
import curve, degrees, erasures, exact80, fan, global_bound, hyperplanes, incidence
import materialize, orthants, prefix, printed, quadratic, references, rigidity, transition, trials


def verify_coordinates():
    data=ROOT/'data'
    fixed={
        'cube7-18':(7,18,Q(9,49),2),
        'cube7-68':(7,68,Q(9,49),467),
        'stars7-36':(7,36,Q(9,49),42),
        'stars7-61':(7,61,Q(9,49),359),
        'zero7-72':(7,72,Q(9,49),546),
        'belt2':(2,5,Q(9,25),1),
        'belt2-repaired':(2,6,Q(9,25),1),
        'belt3':(3,7,Q(9,25),1),
        'belt3-repaired':(3,9,Q(9,25),1),
        'blocked7-76':(7,76,Q(9,49),690),
        'repair7-77':(7,77,Q(9,49),681),
        'repair7-78':(7,78,Q(9,49),672),
        'near7-62':(7,62,Q(9,49),405),
        'face7-49':(7,49,Q(9,49),416),
        'face7-safe49':(7,49,Q(9,49),416),
        'face7-77':(7,77,Q(9,49),651),
        'face7-78':(7,78,Q(9,49),672),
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
    decimals={'cells7-78':(78,'0.452920537141'),
              'cells7-81':(81,'0.452920537141'),
              'cells7-82':(82,'0.520154511840'),
              'cells7-83':(83,'0.525790697868'),
              'candidate7-80':(80,'0.452543809122'),
              'insert7-80':(80,'0.452680759675'),
              'released7-80':(80,'0.453887992064'),
              'layer-search7-80':(80,'0.452680759675'),
              'orbit7-81':(81,'0.454607956688')}
    for n in (68,78,80):
        decimals[f'orbit7-{n}']=(n,'0.452543809122')
    for name,(n,upper) in decimals.items():
        file=data/(name+'.csv')
        q,count,pair=inspect(file,7,n,Q('1e-28' if name.startswith(('orbit','cells')) else '1e-14'))
        require((Q(upper)-Q('1e-12'))**2<q<Q(upper)**2,name)
        if name in ('cells7-78','cells7-81'):
            require(Q('0.45292053714007857621203894912663764236')**2<q
                    <(Q('0.45292053714007857621203894912663764235')+Q('5e-33'))**2,
                    'three-frame transfer')
            require(count==32 and pair==(29,41) and
                    Q('0.4529205371400785762120')**2 < q <
                    Q('0.4529205371400785762121')**2,'three-frame maximum')
        if name in ('orbit7-68','orbit7-78','orbit7-80'):
            require(count==32 and pair==(17,57),'decimal maxima')
            require(Q('0.45254380912131574860034674650064571754')**2<q
                    <(Q('0.45254380912131574860034674650064571753')+Q('4e-33'))**2,
                    'transfer to decimal file')
        print(name,n,'distinct, maximum in',*(decimal(t) for t in enclosure(q)))
    require({f.stem for f in data.glob('*.csv')}==
            set(fixed)|set(decimals)|set(quadratic.CASES),'unchecked coordinate list')
    exact80.check(data/'base7.csv',78)
    exact80.check(data/'orbit7-80.csv')
    exact80.check(data/'cells7-81.csv',81)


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
    p.add_argument('--box-checker',type=Path,help='optional executable compiled from src/boxes.cpp')
    a=p.parse_args()
    suite=unittest.defaultTestLoader.discover(str(ROOT/'tests'))
    if not unittest.TextTestRunner(verbosity=1).run(suite).wasSuccessful():
        raise SystemExit("adversarial controls failed")
    verify_coordinates()
    trial_angles = degrees.run()
    require(trial_angles['base7']==(Q('64.623066474847697'),Q('64.623066474847698'))
            and trial_angles['orbit7-80']==(Q('63.092990390267759'),Q('63.092990390267760'))
            and trial_angles['cells7-81']==(Q('63.068782450857115'),Q('63.068782450857116')),
            'angle enclosures')
    trials.run()
    controls.verify()
    followup.verify()
    orthants.run()
    prefix.run()
    block_group.run()
    incidence.run()
    printed.verify()
    curve.audit()
    erasures.verify()
    hyperplanes.run()
    ten.run()
    face16.audit()
    global_bound.run()
    robust.run()
    retained.run(a.box_checker)
    for file,n,m,counts in (
        (threepoint.SMALL,86,9,[0,0,3,60,250,298,397,170]),
        (threepoint.DEFAULT,85,13,[0,0,2,31,399,943,998,1015,804,798,503,130])
    ):
        require(gridcheck.check(file)==(n,m,(2*m+1)**3),'three-point interpolation')
        require(threepoint.run(file)==(n,m,counts),'three-point exclusion')
    for n in (80,81):
        thresholds.run(n)
    materialize.run()
    x,X,Z,edges=rigidity.core()
    radius=rigidity.stress(x,Z,edges)
    rigidity.rigidity(Z,edges)
    require(radius>Q(1,4000),'local bound')
    v,w=transition.geometry(x)
    transition.insertion(Z,v,w)
    transition.analyze(Z,v,w,False,ROOT/'data/fans')
    centre,Y,links=cells81.check()
    symmetry81.verify(centre,Y,links)
    completion81.files()
    completion81.audit(centre,Y)
    print('Both algebraic codes, local bounds and completion thresholds verified.',flush=True)
    run_fan(ROOT/'data/orbit7-80.csv','orbit7-80',7,(10206,35721),
            ('0.47787155','0.47787197'))
    run_fan(ROOT/'data/candidate7-80.csv','candidate7-80',7,(10144,35504),
            ('0.47787322','0.47787363'))
    if a.references:
        seen=references.verify(a.references)
        run_fan(seen['live-7-79'],'live-7-79',7,(10230,35805),
                ('0.47633418','0.47633460'))
        if 'live-7-80' in seen:
            run_fan(seen['live-7-80'],'live-7-80',0,(10068,35238),
                    ('0.47508855','0.47508856'))
        if 'late-7-80' in seen:
            run_fan(seen['late-7-80'],'late-7-80',7,(10172,35602),
                    ('0.47057239','0.47057276'))
        if 'dec12-7-80' in seen:
            run_fan(seen['dec12-7-80'],'dec12-7-80',7,(10194,35679),
                    ('0.47243164','0.47243201'))
    print('PASS')


if __name__=='__main__':
    main()
