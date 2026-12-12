"""Audit benchmark coverage, budgets, traces, printed figures and archived rows."""
import csv
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
from statistics import median
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from check import inspect, decimal, enclosure
from algebraic import require

RESULTS = ROOT/'results'


def read(name):
    with (RESULTS/name).open(encoding='ascii', newline='') as f:
        return list(csv.DictReader(f))


def key(r):
    return (int(r.get('d', 7)), r['arm'], int(r['seed']))


def run():
    matched, other = read('trials.csv'), read('supplementary.csv')
    arms = ('sobol', 'split', 'public')
    require(len(matched) == 48 and set(map(key, matched)) ==
            {(d,a,i) for d in (7,8) for a in arms for i in range(8)}, 'matched coverage')
    require(len(other) == 16 and set(map(key, other)) ==
            {(7,'layers',i) for i in range(8)} |
            {(7,'additional-public',i) for i in range(8,16)}, 'supplementary coverage')
    score = {key(r):r for r in matched+other}
    traces = {k:[] for k in score}
    for h in read('history.csv'):
        traces[key(h)].append(h)
    endpoints = {}
    by_reference = {}
    for (d,a,i), r in score.items():
        n = 80 if d == 7 else 146
        lo, hi = Q(r['lower']), Q(r['upper'])
        require(int(r.get('n',80)) == n and int(r['evals']) == 20000 and
                0 <= lo <= hi < 1 and hi-lo <= Q('1e-22'), 'trial range')
        hist = traces[d,a,i]
        require(len(hist)==int(r['cycles']) and int(hist[-1]['evals'])==20000, 'budget')
        name, digest = hist[-1]['endpoint'], hist[-1]['sha256']
        cost, value = 0, Q(1)
        for j, h in enumerate(hist, 1):
            require(int(h['cycle'])==j and int(h['evals'])>cost and
                    Q(h['best_float'])<=value and h['endpoint']==name and
                    h['sha256']==digest, 'anneal history')
            cost, value = int(h['evals']), Q(h['best_float'])
        require(abs(value-hi)<Q('2e-14'), 'floating score')
        if name == 'reference':
            require(a.endswith('public'), 'mislabelled reference')
            group = digest, lo, hi, r['i'], r['j']
            require(by_reference.setdefault(d,group)==group, 'reference score')
            continue
        path = RESULTS/name
        require(path.parent in (RESULTS,RESULTS/'points') and path.suffix=='.csv' and
                not path.is_symlink(), 'endpoint path')
        if name not in endpoints:
            file_hash = sha256(path.read_bytes()).hexdigest()
            q,_,pair = inspect(path,d,n,Q('1e-14'))
            endpoints[name] = (file_hash, *map(decimal,enclosure(q)), *map(str,pair))
        require(endpoints[name]==(digest,r['lower'],r['upper'],r['i'],r['j']), name)
    present = {str(p.relative_to(RESULTS)) for glob in ('*-*-*.csv','points/*.csv')
               for p in RESULTS.glob(glob)}
    require(set(endpoints)==present and len(present)==35 and set(by_reference)=={7,8},
            'endpoint inventory')
    # Compare against the rounded paper table, including recorded search times.
    paper = ROOT/'paper' if (ROOT/'paper').exists() else ROOT.parent
    lines = [line for line in (paper/'scores.tex').read_text().splitlines()
             if line.count('&') == 4]
    require(len(lines)==7, 'printed score count')
    for j,(d,a) in enumerate((d,a) for d in (7,8) for a in arms):
        group = [r for r in matched if key(r)[:2]==(d,a)]
        best = min(group,key=lambda r:Q(r['upper']))
        vals = [Q(r['upper']) for r in group]
        cpu = sum(Q(r['search_cpu']) for r in group)
        fields = [t.strip() for t in lines[j+1].rstrip('\\').split('&')]
        require(fields[1].lower()==a and [Q(t) for t in fields[2:]]==
                [round(min(vals),9),round(median(vals),9),round(cpu,2)], 'paper score')
        if d==7 or a=='sobol':
            require(traces[key(best)][-1]['endpoint']==f"{d}-{best['n']}-{a}.csv",
                    'best archived file')
        if a=='public':
            baseline = by_reference[d][1]
            require(sum(x<baseline-Q('1e-10') for x in vals)==(2 if d==7 else 0),
                    'public-start improvement count')
    count = sum(map(len,traces.values()))
    require(count==979, 'anneal count')
    print(f'48 matched and 16 supplementary trials, {count} anneals, '
          f'{len(present)} unique exported endpoints and paper table verified.')


if __name__ == '__main__':
    run()
