"""Build the numerical supplement from local solver outputs.

The 48 matched runs and 16 exploratory runs remain separate. A public
incumbent returned unchanged is identified by digest, never re-exported.
"""
from argparse import ArgumentParser
import csv
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
import sys
from score import run as score_matched
from check import inspect, enclosure, decimal

ROOT = Path(__file__).resolve().parents[1]


def table(file, names, rows):
    with file.open('w', newline='', encoding='ascii') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(names.split())
        writer.writerows(rows)


def prepare(work, out):
    score_matched(work/'runs', out)
    jobs = []
    for d in (7, 8):
        for arm in ('sobol', 'split', 'public'):
            jobs.extend((d, arm, i, work/'runs'/f'{d}-{arm}-{i}') for i in range(8))
    jobs.extend((7, 'layers', i, work/'layer-runs'/f'80-{i}') for i in range(8))
    jobs.extend((7, 'additional-public', i, work/'additional'/f'7-public-{i}')
                for i in range(8, 16))
    points = out/'points'
    points.mkdir(exist_ok=True)
    names = {sha256(f.read_bytes()).hexdigest():f.name for f in out.glob('*-*-*.csv')}
    trace = []
    supplementary = []
    for d, arm, seed, stem in jobs:
        n = 80 if d == 7 else 146
        info = json.loads(stem.with_suffix('.json').read_text())
        if info['evaluations'] != 20000 or info['history'][-1][0] != 20000:
            raise ArithmeticError(stem)
        file = stem.with_suffix('.csv')
        raw = file.read_bytes()
        key = sha256(raw).hexdigest()
        if arm in ('layers', 'additional-public'):
            score, _, pair = inspect(file, d, n, Q('1e-14'))
            l, h = map(decimal, enclosure(score))
            if abs(float(h)-info['best']) > 1.e-13:
                raise ArithmeticError(stem)
            supplementary.append([arm, seed, info['evaluations'], info['anneals_started'],
                                  round(info['search_cpu'], 6), l, h, *pair])
        if arm.endswith('public'):
            ref = work/'private'/f'live-{d}-{n}.csv'
            ref_key = inspect(ref, d, n, Q('1e-14'))[0]
            # Export only public-start runs that genuinely improved on the reference.
            if inspect(file, d, n, Q('1e-14'))[0] >= ref_key-Q('1e-10'):
                names[key] = 'reference'
        if key not in names:
            names[key] = f'points/{d}-{arm}-{seed}.csv'
            (out/names[key]).write_bytes(raw)
        for j, (budget, score) in enumerate(info['history'], 1):
            trace.append([d, arm, seed, j, budget, score, names[key], key])
    table(out/'supplementary.csv', 'arm seed evals cycles search_cpu lower upper i j',
          supplementary)
    table(out/'history.csv', 'd arm seed cycle evals best_float endpoint sha256', trace)
    print(len(jobs), 'runs,', len(trace), 'anneals,',
          len(set(names.values())-{'reference'}), 'unique released endpoints')


if __name__ == '__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--work', type=Path, default=ROOT/'work')
    p.add_argument('--out', type=Path, default=ROOT/'work/rebuilt-results')
    args = p.parse_args()
    prepare(args.work, args.out)
