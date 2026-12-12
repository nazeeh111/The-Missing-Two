"""Archive and recheck the additional published-solver comparison."""
import argparse
import csv
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from statistics import median
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from check import inspect, decimal, enclosure
from algebraic import require
from tuned import REVISION


def table(file,rows):
    with file.open('w',encoding='ascii',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0].keys(),lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def export(folder,out):
    (out/'tuned').mkdir(parents=True,exist_ok=True)
    results=[]
    traces=[]
    for d,n in ((7,80),(8,146)):
        for seed in range(8):
            stem=f'{d}-{seed}'
            meta=json.loads((folder/(stem+'.json')).read_text())
            require((meta['d'],meta['n'],meta['seed'],meta['evals'],meta['version'])==
                    (d,n,seed,20000,REVISION),'trial or revision')
            raw=folder/(stem+'.csv')
            score,h,p=inspect(raw,d,n,Q('1e-14'))
            lower,upper=map(decimal,enclosure(score))
            require(abs(meta['best']-float(upper))<2e-14,'monitor score')
            results.append(dict(d=d,n=n,seed=seed,evals=meta['evals'],checks=meta['checks'],
                init_cpu=meta['init_cpu'],search_cpu=meta['search_cpu'],lower=lower,
                upper=upper,i=p[0],j=p[1],numpy=meta['numpy'],scipy=meta['scipy'],
                revision=meta['version'],sha256=meta['sha256']))
            for seen,value in meta['history']:
                traces.append(dict(d=d,seed=seed,evals=seen,incumbent=value))
            (out/'tuned'/raw.name).write_bytes(raw.read_bytes())
    table(out/'tuned.csv',results)
    table(out/'tuned-trace.csv',traces)


def verify(folder=ROOT/'results'):
    def read(f):
        with (folder/f).open(encoding='ascii',newline='') as data:
            return list(csv.DictReader(data))
    records=read('tuned.csv')
    progress=read('tuned-trace.csv')
    require(len(records)==16 and len(progress)==640,'tuned coverage')
    for d,n in ((7,80),(8,146)):
        group=[r for r in records if int(r['d'])==d]
        require([int(r['seed']) for r in group]==list(range(8)),'tuned seed list')
        for i,r in enumerate(group):
            require(int(r['evals'])==20000 and int(r['n'])==n and
                    int(r['checks'])>=1 and r['revision']==REVISION,'control parameters')
            p=folder/'tuned'/f'{d}-{i}.csv'
            require(sha256(p.read_bytes()).hexdigest()==r['sha256'],'control hash')
            score,h,pair=inspect(p,d,n,Q('1e-14'))
            require(tuple(map(decimal,enclosure(score)))==(r['lower'],r['upper'])
                    and pair==(int(r['i']),int(r['j'])),'tuned enclosure')
            series=[(int(a['evals']),Q(a['incumbent'])) for a in progress
                    if (int(a['d']),int(a['seed']))==(d,i)]
            require([b for b,x in series]==list(range(500,20001,500)) and
                    all(x>=y for (_,x),(_,y) in zip(series,series[1:])) and
                    abs(series[-1][1]-Q(r['upper']))<Q('2e-14'),'control trace')
        scores=[Q(r['upper']) for r in group]
        print('Tuned solver',d,n,'best',decimal(min(scores)),'median',
              decimal(round(median(scores),15),15),'search CPU',
              round(sum(float(r['search_cpu']) for r in group),3),'init CPU',
              round(sum(float(r['init_cpu']) for r in group),3),'extra checks',
              sum(int(r['checks']) for r in group),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--from-runs',type=Path)
    p.add_argument('--results',type=Path,default=ROOT/'results')
    a=p.parse_args()
    if a.from_runs:
        export(a.from_runs,a.results)
    verify(a.results)
