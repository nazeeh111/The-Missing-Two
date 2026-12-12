"""Eight matched seeds for three 81-row starts, as specified in the follow-up."""
from benchmark import ROOT, episode, gradient_test, np, scipy
from polar import input_points
import argparse
import json
from pathlib import Path
from time import process_time


def run(label,seed,out,public):
    start=process_time()
    x=input_points(label,public)
    init=process_time()-start
    y,meta=episode(x,seed,20000)
    meta.update(d=7,n=81,kind=label,seed=seed,init_cpu=init,
                numpy=np.__version__,scipy=scipy.__version__)
    out.mkdir(exist_ok=True,parents=True)
    stem=out/f'{label}-{seed}'
    np.savetxt(stem.with_suffix('.csv'),y,fmt='%.17g',delimiter=',')
    stem.with_suffix('.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(label,seed,meta['evaluations'],meta['best'],round(meta['search_cpu'],3),
          meta['anneals_started'],flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=ROOT/'work/polar-trials')
    p.add_argument('--public',type=Path,default=ROOT/'work/private')
    p.add_argument('--seeds',type=int,nargs='+',default=list(range(8)))
    args=p.parse_args()
    gradient_test()
    for seed in args.seeds:
        for arm in ('polar','layers','public'):
            run(arm,seed,args.out,args.public)
