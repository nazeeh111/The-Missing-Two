"""Additional searches from Table-independent 27-point layers. Float discovery."""
from benchmark import np, episode, ROOT, unit, shake
from layers import layers
from polish import anneal, peak, refine
import argparse, json, math
from pathlib import Path


def start(n, seed):
    def value(a):
        return a if type(a) is int else math.sqrt(3)*int(a[2:])
    # Omit one equatorial or outer point in alternate 80-point trials.
    x=unit(np.array([[value(a) for a in v] for v in layers()]))
    if n==80:
        x=np.delete(x, 0 if seed%2 else -1, axis=0)
    rng=np.random.default_rng(4700+seed)
    return shake(x,rng,(.013,.024,.041,.070)[seed//2%4],4.0)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=ROOT/'work/layer-runs')
    p.add_argument('--seeds',nargs='+',type=int,default=list(range(8)))
    p.add_argument('--n',type=int,choices=(80,81),default=80)
    p.add_argument('--budget',type=int,default=20000)
    a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    for seed in a.seeds:
        x=start(a.n,seed)
        y,info=episode(x,seed,a.budget)
        f=a.out/f'{a.n}-{seed}.csv'
        np.savetxt(f,y,delimiter=',',fmt='%.17g')
        f.with_suffix('.json').write_text(json.dumps(info,indent=2)+'\n')
        print(f.name,peak(y),flush=True)
