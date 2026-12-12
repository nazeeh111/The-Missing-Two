"""A post-protocol comparator using Vahteristo's public per-instance solver.

The external checkout is optional and never packaged. An observer counts
full calls including initialization and line search. It records incumbents
without feeding them back, and stops before the first excess evaluation.
"""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from time import process_time
from unittest.mock import patch

for variable in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS',
                 'MKL_NUM_THREADS','BLIS_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[variable] = '1'

ROOT = Path(__file__).resolve().parents[1]
REVISION = 'faba465090df138bd9945aef7671fd1078f2132c'


class StopTrial(Exception):
    pass


def pinned(root):
    def git(*args):
        return subprocess.check_output(['git','-C',str(root),*args],text=True).strip()
    if git('rev-parse','HEAD')!=REVISION or git('status','--porcelain','--','sphcode'):
        raise ValueError('expected the clean public sphcode source at '+REVISION)
    sys.path.insert(0,str(root.resolve()))
    from sphcode import episode
    if Path(episode.__file__).resolve()!=root.resolve()/'sphcode/episode.py':
        raise ImportError('unexpected solver path')
    return episode


def run(ep,d,seed,out,cap):
    import numpy as np
    import scipy
    from sphcode.sources import per_instance_entry
    n = {7:80,8:146}[d]
    params = per_instance_entry(n,d)['u']
    ep.sobol_fps.cache_clear()
    initial_time = process_time()
    ep.sobol_fps(n,d)
    init_cpu = process_time()-initial_time
    best,winner,used,score_calls = 1,None,0,0
    history = []
    original_score = ep.max_cosine

    def track_checks(pts):
        nonlocal score_calls
        score_calls += 1
        return original_score(pts)

    class Meter(ep.LogSumExp):
        def value_and_grad(self,z,beta):
            nonlocal best,winner,used
            if used==cap:
                raise StopTrial
            loss,grad = super().value_and_grad(z,beta)
            used += 1
            # Match the all-evaluation incumbent convention of benchmark.py.
            # This extra monitor, timed with search, cannot alter the solver.
            pts = ep.normalize(z.reshape(n,d))
            value = original_score(pts)
            if value < best:
                best,winner = value,pts.copy()
            if used%500==0 or used==cap:
                history.append([used,best])
            return loss,grad

    t = process_time()
    with patch.object(ep,'LogSumExp',Meter),patch.object(ep,'max_cosine',track_checks):
        try:
            ep.run_episode(n,d,params,float('inf'),seed)
        except StopTrial:
            pass
    cpu = process_time()-t
    if used!=cap or winner is None or abs(original_score(winner)-best)>1e-14:
        raise ArithmeticError('incomplete trial')
    out.mkdir(parents=True,exist_ok=True)
    path = out/f'{d}-{seed}.csv'
    np.savetxt(path,winner,delimiter=',',fmt='%.17g')
    log = dict(d=d,n=n,seed=seed,evals=used,checks=score_calls,best=best,
               init_cpu=init_cpu,search_cpu=cpu,version=REVISION,
               history=history,numpy=np.__version__,scipy=scipy.__version__,
               sha256=sha256(path.read_bytes()).hexdigest())
    path.with_suffix('.json').write_text(json.dumps(log,indent=2)+'\n')
    print(d,n,seed,used,best,'checks',score_calls,'cpu',round(cpu,3),flush=True)


if __name__=='__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--solver',type=Path,default=ROOT/'work/vahteristo')
    p.add_argument('--out',type=Path,default=ROOT/'work/tuned')
    p.add_argument('--dimensions',type=int,nargs='+',choices=(7,8),default=[7,8])
    p.add_argument('--seeds',type=int,nargs='+',default=range(8))
    p.add_argument('--budget',type=int,default=20000)
    a=p.parse_args()
    ep=pinned(a.solver)
    for i in a.seeds:
        for d in a.dimensions:
            run(ep,d,i,a.out,a.budget)
