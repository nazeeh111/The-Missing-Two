"""Prospective 81-row comparisons after the fixed-core threshold calculation."""
from benchmark import np, unit, ROOT
from layers import layers
from polish import refine, peak
import argparse
import csv
import math
from pathlib import Path
from time import process_time


def input_points(name,public):
    if name=='layers':
        def value(a):
            return a if isinstance(a,int) else math.sqrt(3)*int(a[2:])
        return unit(np.array([[value(a) for a in v] for v in layers()]))
    path = public/'live-7-81.csv' if name=='public' else ROOT/'data/orbit7-81.csv'
    points=unit(np.loadtxt(path,delimiter=','))
    if points.shape!=(81,7):
        raise ValueError('wrong input size')
    return points


def run(out,public):
    out.mkdir(exist_ok=True,parents=True)
    for label in ('polar','public','layers'):
        x=input_points(label,public)
        trace=[]
        start=process_time()
        y=refine(x,60,trace)
        cpu=process_time()-start
        np.savetxt(out/(label+'.csv'),y,fmt='%.17g',delimiter=',')
        with (out/(label+'-trace.csv')).open('w',newline='') as w:
            writer=csv.writer(w,lineterminator='\n')
            writer.writerow(('lp','near_pairs','next_radius','peak','lp_success'))
            writer.writerows(trace)
        print(label,peak(x),peak(y),'LPs',len(trace),'CPU',round(cpu,6),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=ROOT/'work/polar')
    p.add_argument('--public',type=Path,default=ROOT/'work/private')
    a=p.parse_args()
    run(a.out,a.public)
