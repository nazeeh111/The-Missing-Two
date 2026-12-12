"""Exact audits for the 81-point trials and the two later 80-row references."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from statistics import median
import csv
import json
import sys
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from algebraic import require
from check import inspect,decimal,enclosure
from controls import table

ARMS=('polar','layers','public','refresh','third')
EXPORTED={(k,i) for k in ('polar','layers') for i in range(8)}|{('refresh',2),('third',2)}


def export(work,out):
    (out/'followup').mkdir(exist_ok=True,parents=True)
    values=[]
    histories=[]
    for k in ARMS:
        for i in range(8):
            if k in ('refresh','third'):
                runs='updated-runs' if k=='refresh' else 'dec12-runs'
                f=work/runs/f'7-public-{i}.csv'
                n=80
            else:
                f=work/'polar-trials'/f'{k}-{i}.csv'
                n=81
            meta=json.loads(f.with_suffix('.json').read_text())
            require((meta['d'],meta['n'],meta['seed'],meta['kind'],meta['evaluations'])==
                    (7,n,i,'public' if n==80 else k,20000),'follow-up run')
            q,_,pair=inspect(f,7,n,Q('1e-14'))
            lo,hi=map(decimal,enclosure(q))
            require(abs(meta['best']-float(hi))<2.e-14,'float peak')
            name='reference'
            if (k,i) in EXPORTED:
                name=f'followup/{k}-{i}.csv'
                (out/name).write_bytes(f.read_bytes())
            values.append(dict(d=7,n=n,arm=k,seed=i,evals=meta['evaluations'],
                init_cpu=meta['init_cpu'],search_cpu=meta['search_cpu'],
                cycles=meta['anneals_started'],lower=lo,upper=hi,i=pair[0],j=pair[1],
                numpy=meta['numpy'],scipy=meta['scipy'],endpoint=name,
                sha256=sha256(f.read_bytes()).hexdigest()))
            for j,(seen,incumbent) in enumerate(meta['history'],1):
                histories.append(dict(arm=k,seed=i,cycle=j,evals=seen,incumbent=incumbent))
    table(out/'followup.csv',values)
    table(out/'followup-trace.csv',histories)


def verify(folder=ROOT/'results'):
    def read(name):
        with (folder/name).open(encoding='ascii',newline='') as f:
            return list(csv.DictReader(f))
    records=read('followup.csv')
    history=read('followup-trace.csv')
    require(len(records)==40 and len(history)==sum(int(r['cycles']) for r in records),
            'coverage of follow-up')
    for k in ARMS:
        group=[r for r in records if r['arm']==k]
        require([int(r['seed']) for r in group]==list(range(8)),'seed list')
        unchanged=set()
        for i,r in enumerate(group):
            n=80 if k in ('refresh','third') else 81
            require((r['d'],int(r['n']),int(r['evals']))==('7',n,20000),'dimensions')
            trace=[(int(t['cycle']),int(t['evals']),Q(t['incumbent']))
                   for t in history if (t['arm'],int(t['seed']))==(k,i)]
            require(len(trace)==int(r['cycles']) and trace[-1][1]==20000 and
                    [a for a,b,c in trace]==list(range(1,len(trace)+1)) and
                    all(v<y and w>=z for (_,v,w),(_,y,z) in zip(trace,trace[1:])) and
                    abs(trace[-1][2]-Q(r['upper']))<Q('2e-14'),'trace')
            if (k,i) not in EXPORTED:
                require(r['endpoint']=='reference','omitted public input')
                unchanged.add((r['sha256'],r['lower'],r['upper'],r['i'],r['j']))
                base={'public':'0.4529374953062867','refresh':'0.4526313466696965',
                      'third':'0.4525888754528784'}[k]
                require(abs(Q(r['upper'])-Q(base))<Q('1e-14'),'public normalization')
                continue
            require(r['endpoint']==f'followup/{k}-{i}.csv','file label')
            path=folder/r['endpoint']
            require(sha256(path.read_bytes()).hexdigest()==r['sha256'],'hash')
            q,_,pair=inspect(path,7,n,Q('1e-14'))
            require(tuple(map(decimal,enclosure(q)))==(r['lower'],r['upper']) and
                    pair==(int(r['i']),int(r['j'])),'winner')
        require(len(unchanged)==int(k in ('public','refresh','third')),'reference variants')
        scores=[Q(r['upper']) for r in group]
        print('Follow-up',k,n,'best',decimal(min(scores)),'median',
              decimal(round(median(scores),15),15),'search CPU',
              round(sum(float(r['search_cpu']) for r in group),3),'init CPU',
              round(sum(float(r['init_cpu']) for r in group),3),flush=True)
    for label,count in [('layers',14),('polar',48),('public',14)]:
        trace=read(f'polish/{label}.csv')
        require(len(trace)==count and [int(t['lp']) for t in trace]==list(range(1,count+1))
                and all(Q(a['peak'])>=Q(b['peak']) for a,b in zip(trace,trace[1:])),
                'linear programs')
        if label=='polar':
            q,_,_=inspect(folder/'polish/endpoint.csv',7,81,Q('1e-14'))
            require(q<Q('0.452920537141')**2 and
                    abs(float(q)-float(trace[-1]['peak'])**2)<1.e-14,'polar witness')
    print(len(history),'follow-up anneals. Three deterministic refinement traces checked.')


if __name__=='__main__':
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('--work',type=Path)
    cli.add_argument('--out',type=Path,default=ROOT/'results')
    opt=cli.parse_args()
    if opt.work:
        export(opt.work,opt.out)
        (opt.out/'polish').mkdir(exist_ok=True)
        for label in ('layers','polar','public'):
            (opt.out/f'polish/{label}.csv').write_bytes((opt.work/f'polar/{label}-trace.csv').read_bytes())
        (opt.out/'polish/endpoint.csv').write_bytes((opt.work/'polar/polar.csv').read_bytes())
    verify(opt.out)
