#!/usr/bin/env python3
"""Cost-matched unrestricted annealing. Float64 exploration only.

The independent, split and public starts use identical solvers. Every evaluation,
including line searches and the initial score, is charged against the same cap.
"""
import os
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS',
             'MKL_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[name] = '1'
import argparse
import json
import math
from pathlib import Path
from time import process_time
import numpy as np
import scipy
from scipy.optimize import minimize
from scipy.special import ndtri
from scipy.stats import qmc

ROOT = Path(__file__).resolve().parents[1]


def unit(x):
    return x / np.linalg.norm(x, axis=1, keepdims=True)


def start(kind, d, n, seed, public):
    if kind == 'public':
        x = np.loadtxt(public, delimiter=',')
        if x.shape != (n, d):
            raise ValueError('wrong public file')
        return unit(x)
    if kind == 'split':
        def value(token):
            a, _, b = token.partition(':')
            return int(a) + int(b or 0)*math.sqrt(13 if d == 7 else 3)
        lines = (ROOT / 'data' / f'split{d}.csv').read_text().splitlines()
        return unit(np.array([[value(t) for t in s.split(',')] for s in lines]))
    if kind != 'sobol':
        raise ValueError(kind)
    pool = unit(ndtri(qmc.Sobol(d, scramble=True, seed=seed).random_base2(12)))
    chosen = [0]
    cosines = pool @ pool[0]
    for _ in range(1, n):
        k = int(cosines.argmin())
        chosen.append(k)
        np.maximum(cosines, pool @ pool[k], out=cosines)
    return pool[chosen]


def loss(z, shape, beta):
    y = z.reshape(shape)
    length = np.linalg.norm(y, axis=1, keepdims=True)
    x = y / length
    dots = x @ x.T
    np.fill_diagonal(dots, -np.inf)
    peak = dots.max()
    dots -= peak
    dots *= beta
    np.exp(dots, out=dots)
    total = dots.sum()/2
    grad = (dots @ x)/total
    grad -= (x*grad).sum(axis=1, keepdims=True)*x
    return peak + math.log(total)/beta, (grad / length).ravel(), peak, x


def shake(x, rng, sigma, nu):
    z = rng.standard_normal(x.shape)
    z -= (z*x).sum(axis=1, keepdims=True)*x
    theta = (sigma*np.linalg.norm(z, axis=1)/math.sqrt(x.shape[1]-1)
             *np.sqrt(nu/rng.chisquare(nu, len(x))))[:, None]
    return np.cos(theta)*x + np.sin(theta)*unit(z)


class Budget(Exception):
    pass


def episode(x, seed, cap):
    rng = np.random.default_rng(52000 + seed)
    # Cycle over four rollback scales per seed. Each arm sees the same schedule.
    hardness = np.geomspace(24, 2.4e6, 16)
    phase = 0
    best = math.inf
    winner = None
    used = 0
    trail = []
    t0 = process_time()
    def objective(z):
        nonlocal best, winner, used
        if used >= cap:
            raise Budget
        f, g, score, u = loss(z, x.shape, beta)
        used += 1
        if score < best:
            best, winner = float(score), u.copy()
        return f, g
    while used < cap:
        # The first explicit score is included. Do not perturb a tied seed
        # until the initial geometry has been scored for every arm.
        if phase == 0:
            beta = 100.0
            objective(x.ravel())
            x = shake(x, rng, 0.002, 6.0)
            schedule = [100.] + list(hardness)
        else:
            index = (seed+phase) % 4
            x = shake(x, rng, (0.014, 0.065, 0.020, 0.003)[index],
                      (2.0, 4.0, 1.5, 3.0)[index])
            schedule = hardness[(3, 1, 4, 7)[index]:]
        for beta in schedule:
            if used == cap:
                break
            try:
                opt = minimize(objective, x.ravel(), jac=True, method='L-BFGS-B',
                               options=dict(maxcor=12, ftol=3e-11, gtol=1e-11,
                                            maxiter=230, maxls=30))
                x = unit(opt.x.reshape(x.shape))
            except Budget:
                pass
        phase += 1
        trail.append([used, best])
    return winner, dict(evaluations=used, best=best, anneals_started=phase,
                        search_cpu=process_time()-t0, history=trail)


def task(d, kind, seed, cap, path, output):
    n = {7:80, 8:146}[d]
    t0 = process_time()
    x = start(kind, d, n, seed, path / f'live-{d}-{n}.csv')
    init = process_time()-t0
    best, result = episode(x, seed, cap)
    result.update(d=d, n=n, kind=kind, seed=seed, init_cpu=init,
                  numpy=np.__version__, scipy=scipy.__version__)
    output.mkdir(parents=True, exist_ok=True)
    stem = output / f'{d}-{kind}-{seed}'
    np.savetxt(stem.with_suffix('.csv'), best, delimiter=',', fmt='%.17g')
    stem.with_suffix('.json').write_text(json.dumps(result, indent=2)+'\n')
    print(d, kind, seed, result['evaluations'], result['best'],
          round(result['search_cpu'], 3), result['anneals_started'], flush=True)


def gradient_test():
    rng = np.random.default_rng(8931)
    x = rng.normal(size=(26, 7))
    v = rng.normal(size=x.size)
    z = x.ravel()
    h = 2.e-6
    for beta in (1., 31., 1.e4):
        _, g, score, _ = loss(z, x.shape, beta)
        slope = (loss(z+h*v, x.shape, beta)[0]-loss(z-h*v, x.shape, beta)[0])/(2*h)
        if abs(slope-g@v) > 1.e-7 or not -1 < score < 1:
            raise ArithmeticError('gradient or peak check failed')
    print('gradient check passed', flush=True)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--arms', nargs='+', choices=['sobol','split','public'],
                   default=['sobol','split','public'])
    p.add_argument('--seeds', nargs='+', type=int, default=list(range(8)))
    p.add_argument('--dimensions', nargs='+', type=int, choices=(7,8), default=[7,8])
    p.add_argument('--budget', type=int, default=20000)
    p.add_argument('--public', type=Path, default=ROOT/'work/private')
    p.add_argument('--out', type=Path, default=ROOT/'work/runs')
    a = p.parse_args()
    if a.budget < 2:
        p.error('need at least two evaluations')
    gradient_test()
    for seed in a.seeds:
        for d in a.dimensions:
            for arm in a.arms:
                task(d, arm, seed, a.budget, a.public, a.out)
