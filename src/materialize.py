"""Decimal representatives of the exact algebraic orbits and the two polar rows.
The existence and angular bounds are proved separately by algebraic.py,
transition.py and rigidity.py. Recheck the rounded versions with check.py.
"""
from decimal import Decimal as D, localcontext
from pathlib import Path
from algebraic import core, rounded_rows, S, require
from transition import geometry, insertion

ROOT=Path(__file__).resolve().parents[1]


def data():
    x,X,Z,_=core()
    v,w=geometry(x)
    insertion(Z,v,w)
    original=rounded_rows(x,X).splitlines()
    result={n:'\n'.join(original[:n])+'\n' for n in (68,78,80)}
    with localcontext() as ctx:
        ctx.prec=85
        a,b,d,e=[D(t)/S for t in x[4:8]]
        norm=lambda pair:sum(t*t for t in pair).sqrt()
        normalized=lambda row:[z/norm(row) for z in row]
        v,w=normalized([a+d,b+e]),normalized([d-a,e-b])
        q=norm([a+d,b+e])/2
        u=norm([d-a,e-b])/2
        low,high=D('.45460'),D('.45461')
        for _ in range(215):
            t=(low+high)/2
            c=((1+t)/2).sqrt()
            f=((1-t)/2).sqrt()
            if q*c+u*f>t:
                low=t
            else:
                high=t
        y=[]
        for k in (0,2):
            i,j=850037,-152102
            for _ in range(4):
                z=[0]*4
                z[k:k+2]=i,j
                y.append(z+[0,-354972,-358187])
                i,j=-j,i
        y.extend([[0]*4+[i,-315625,-381807] for i in (868680,-868680)])
        y.append([0]*5+[-z for z in v])
        for sign in (-1,1):
            y.append([0]*5+[c*g+sign*f*h for g,h in zip(v,w)])
        rows=[normalized([D(t) for t in row]) for row in y]
        result[81]=result[68]+''.join(','.join(f'{z:.32f}' for z in row)+'\n' for row in rows)
    return result


def run(write=False):
    for n,s in data().items():
        path=ROOT/'data'/f'orbit7-{n}.csv'
        if write:
            path.write_text(s,encoding='ascii')
        require(s==path.read_text(encoding='ascii'),path)
        print(path.name,'reproduced')


if __name__=='__main__':
    import sys
    run('--write' in sys.argv)
