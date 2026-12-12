"""Summarize every completed matched run with exact coordinate re-scoring."""
from fractions import Fraction as F
import csv, json, sys
from pathlib import Path
from statistics import median
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from check import inspect, enclosure, decimal


def run(folder, out):
    out.mkdir(parents=True, exist_ok=True)
    records=[]
    for d,n in [(7,80),(8,146)]:
        for arm in ['sobol','split','public']:
            for seed in range(8):
                stem=folder/f'{d}-{arm}-{seed}'
                a=json.loads(stem.with_suffix('.json').read_text())
                if (a['d'],a['n'],a['kind'],a['seed'],a['evaluations'])!=(d,n,arm,seed,20000):
                    raise ValueError(stem)
                score,hits,pair=inspect(stem.with_suffix('.csv'),d,n,F(1,10**14))
                low,high=map(decimal,enclosure(score))
                if abs(a['best']-float(high))>2.e-14:
                    raise ValueError(f'{stem}: float score disagrees with saved file')
                records.append(dict(d=d,n=n,arm=arm,seed=seed,evals=a['evaluations'],
                    init_cpu=a['init_cpu'],search_cpu=a['search_cpu'],cycles=a['anneals_started'],
                    lower=low,upper=high,i=pair[0],j=pair[1],numpy=a['numpy'],scipy=a['scipy']))
    with (out/'trials.csv').open('w', newline='') as f:
        writer=csv.DictWriter(f,fieldnames=records[0],lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)
    for d,n in [(7,80),(8,146)]:
        for arm in ['sobol','split','public']:
            g=[r for r in records if r['arm']==arm and r['d']==d]
            vals=[float(r['upper']) for r in g]
            best=min(g,key=lambda r:r['upper'])
            print(d,n,arm,best['seed'],best['upper'],f'{median(vals):.12f}',
                  round(sum(r['search_cpu'] for r in g),3),round(sum(r['init_cpu'] for r in g),3))
            if arm=='sobol' or (arm=='split' and d==7) or (arm=='public' and d==7):
                src=folder/f"{d}-{arm}-{best['seed']}.csv"
                (out/f'{d}-{n}-{arm}.csv').write_bytes(src.read_bytes())


if __name__=='__main__':
    run(Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'work/runs',
        Path(sys.argv[2]) if len(sys.argv)>2 else ROOT/'results')
