"""Floating candidate generation for insertion, followed by local motion.
The signed and integer certificates are separate. A search miss proves nothing.
"""
from benchmark import ROOT, np, unit, minimize, loss
from scipy.spatial import ConvexHull
from polish import peak, anneal, refine
import argparse
from pathlib import Path


def hole(x):
    hull = ConvexHull(x)
    # For origin in the interior each outward facet normal is a candidate.
    # The smallest offset approximates the best possible first insertion.
    if np.any(hull.equations[:,-1]>=0):
        raise ValueError("need the origin strictly inside the input hull")
    j = int(hull.equations[:,-1].argmax())
    p = hull.equations[j,:-1]
    p = p/np.linalg.norm(p)
    return p, float((x@p).max()), hull.simplices[j]


def relax(x, idx, betas):
    # Freeze the old directions outside this set even during line searches.
    y=x.copy()
    for beta in betas:
        def fg(z):
            y[idx]=z.reshape(-1,x.shape[1])
            f,g,_,_ = loss(y.ravel(),x.shape,beta)
            return f,g.reshape(x.shape)[idx].ravel()
        o=minimize(fg, y[idx].ravel(), method='L-BFGS-B', jac=True,
                   options=dict(ftol=1.e-13,maxiter=400,maxcor=16))
        y[idx]=unit(o.x.reshape(-1,x.shape[1]))
    return y


def repair(x):
    p,c,neighbors=hole(x)
    print(len(x), 'old',peak(x),'insertion estimate',c,'facet rows',neighbors+1,flush=True)
    y=np.vstack([x,p])
    if c <= peak(x):
        return y
    for threshold in [None, .30, .08, -.30]:
        active = (np.append(neighbors,len(x)) if threshold is None
                  else np.flatnonzero(y @ p > threshold))
        y=relax(y,active,[150,1500,20000,300000])
        print('after releasing',len(active),'rows',peak(y),flush=True)
    idx=np.arange(len(y))
    y=relax(y,idx,[100,300,1000,4000,25000,150000])
    return refine(anneal(y),45)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('file',type=Path)
    p.add_argument('--out',type=Path)
    a=p.parse_args()
    x=unit(np.loadtxt(a.file,delimiter=','))
    if a.out is not None:
        new=repair(x)
        np.savetxt(a.out,new,fmt='%.17g',delimiter=',')
        print('new',len(new),peak(new))
    else:
        print('numerical insertion estimate only',hole(x))
