"""Extra exploratory refinement, separate from the matched-cost comparison."""
from benchmark import np, minimize, loss, unit
import argparse
from pathlib import Path
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from time import process_time


def peak(x):
    a = x @ x.T
    np.fill_diagonal(a,-np.inf)
    return float(a.max())


def refine(x, steps=60, trace=None):
    """Tangent linear programs and exact retractions, with a trust region."""
    n,d = x.shape
    p = n*d
    radius = .0005
    for it in range(steps):
        a = x @ x.T
        np.fill_diagonal(a,-np.inf)
        t = a.max()
        i,j = np.where(np.triu(a >= t-max(.0001, 5*radius*np.sqrt(d)), 1))
        # Deltas relative to radius; scale objective for tiny trust regions.
        m = len(i)
        row = np.arange(m)
        q = np.arange(d)
        cols = np.column_stack((i[:,None]*d+q,j[:,None]*d+q,np.full(m,p)))
        val = np.column_stack((x[j],x[i],-np.ones(m)))
        aub = coo_matrix((val.ravel(), (row.repeat(2*d+1),cols.ravel())), shape=(m,p+1))
        aeq = coo_matrix((x.ravel(), (np.arange(n).repeat(d), np.arange(p))),shape=(n,p+1))
        f = np.zeros(p+1)
        f[p] = 1
        lp = linprog(f, A_ub=aub, b_ub=(t-a[i,j])/radius,
                     A_eq=aeq, b_eq=np.zeros(n), bounds=(-1.,1.),method='highs',
                     options={'primal_feasibility_tolerance':1.e-9,
                              'dual_feasibility_tolerance':1.e-9})
        if not lp.success:
            radius *= .25
        else:
            step = lp.x[:p].reshape(n,d)
            y = unit(x + radius*step)
            gain = t-peak(y)
            if gain > 0:
                x = y
                if gain >= -.8*lp.fun*radius:
                    radius *= 1.3
                else:
                    radius *= .8
            else:
                radius *= .32
        if trace is not None:
            trace.append((it+1,m,float(radius),peak(x),bool(lp.success)))
        if radius < 1e-10:
            break
    return x


def anneal(x, maxiter=850):
    best, score = x, peak(x)
    for beta in (2e5, 1e6, 6e6, 5e7, 4e8, 3e9, 3e10, 3e11, 3e12):
        def fg(z):
            f,g,_,_ = loss(z, x.shape, beta)
            return f,g
        result = minimize(fg, x.ravel(), jac=True, method='L-BFGS-B',
                          options=dict(ftol=2.3e-15, gtol=1.e-13, maxiter=maxiter,
                                       maxls=40,maxcor=24))
        x = unit(result.x.reshape(x.shape))
        candidate = peak(x)
        if candidate < score:
            best,score = x,candidate
    return best


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('inputs', type=Path, nargs='+')
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--steps', type=int, default=60)
    args = parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for f in args.inputs:
        tic = process_time()
        x = unit(np.loadtxt(f, delimiter=','))
        before = peak(x)
        y = anneal(x)
        print(f.name, before, 'annealed',peak(y),flush=True)
        z = refine(y, args.steps)
        print('refined',peak(z),'CPU',round(process_time()-tic,3),flush=True)
        np.savetxt(args.out/f.name, z, fmt='%.17g', delimiter=',')
