#!/usr/bin/env python3
"""Optional numerical search for an auxiliary polynomial using a finite set of triples."""
import os
from argparse import ArgumentParser
from pathlib import Path

for library in ('OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[library]='1'
import numpy as np

ROOT=Path(__file__).resolve().parents[1]


def gegenbauer(t,d,m,scale=1):
    z=[np.ones_like(t),t]
    for k in range(1,m):
        z.append(((2*k+d-2)*t*z[-1]-k*scale*z[-2])/(k+d-2))
    return np.asarray(z).T


class Model:
    def __init__(self,m,N):
        self.m=m
        self.N=N
        # LP weights, unconstrained sampled upper value, symmetric matrix entries.
        n=2*m+1
        self.blocks=[]
        for r in range(m+1,0,-1):
            i,j=np.triu_indices(r)
            self.blocks.append((slice(n,n+len(i)),i,j,np.where(i==j,1.,2.),r))
            n+=len(i)
        self.n=n
        self.trace=np.r_[np.ones(2*m),0.,np.hstack([(i==j)*1. for _,i,j,_,_ in self.blocks])]

    def matrices(self,x):
        for block,i,j,_,r in self.blocks:
            M=np.empty((r,r))
            M[i,j]=M[j,i]=x[block]
            yield M

    def constraints(self,points):
        # One row per sampled triple. Use H/3 for convenience.
        V=[np.polynomial.chebyshev.chebvander(1.4*t+.4,self.m) for t in points.T]
        D=np.zeros((len(points),self.n))
        D[:,2*self.m]=-1
        for a,b,c in ((0,1,2),(1,2,0),(2,0,1)):
            x,y,z=points[:,a],points[:,b],points[:,c]
            D[:,:2*self.m]+=(gegenbauer(x,7,2*self.m)[:,1:]+1/(self.N-1))/3
            Q=gegenbauer(z-x*y,6,self.m,(1-x*x)*(1-y*y))
            u,v=V[a],V[b]
            for k,(block,i,j,w,r) in enumerate(self.blocks):
                mixed=(u[:,i]*v[:,j]+v[:,i]*u[:,j])*((self.N-2)/6*Q[:,k])[:,None]
                pure=u[:,i]*u[:,j]*(((1-x*x)**k)/3)[:,None]
                D[:,block]+=(mixed+pure)*w
        return np.vstack((D,self.trace)),np.r_[np.zeros(len(points)),1.]

    def interior(self,A):
        # A strictly feasible start. Give the two-point LP most of the initial weight.
        x=np.zeros(self.n)
        x[:2*self.m]=.6*1.e-5/87
        x[0:5]=.6*np.array([3216722173/33,2799639990/11,273537831770/663,
                         4259105088/11,618358303584/2717])/16739727/87
        x[8]=.6*(23612624896/323/16739727)/87
        x[2*self.m]=.1
        for block,i,j,_,_ in self.blocks:
            x[block]=np.where(i==j,.00001,0.)
        x[2*self.m]+=max(0,np.max(A@x))
        return x

    def change(self,x):
        # Work in coordinates where scalar and log-determinant barriers have
        # identity Hessian. Each matrix change is L J L^T with L L^T = M.
        d=2*self.m
        U=np.zeros((self.n,self.n))
        U[np.arange(d),np.arange(d)]=x[:d]
        U[d,d]=1.
        for M,(block,i,j,w,_) in zip(self.matrices(x),self.blocks):
            L=np.linalg.cholesky(M)
            U[block,block]=(L[np.ix_(i,i)]*L[np.ix_(j,j)]+
                            L[np.ix_(i,j)]*L[np.ix_(j,i)])*(np.sqrt(w)*.5)
        return U

    def search(self,points):
        A,b=self.constraints(points)
        x=self.interior(A)
        d=2*self.m
        weight,stages=(.011,11) if self.N==86 else (.005,13)
        for stage in range(stages):
            mu=.0005*.25**stage
            for iteration in range(40):
                residual=b-A@x
                if min(residual)<=0 or min(x[:d])<=0:
                    raise ArithmeticError('lost interior')
                U=self.change(x)
                Z=(A@U)/residual[:,None]
                gradient=U[d]/mu+weight*Z.sum(axis=0)-self.trace
                H=weight*(Z.T@Z)+np.eye(self.n)
                H[d,d]-=1.
                v=-np.linalg.solve(H,gradient)
                decrement=-(v@gradient)
                if decrement<0:
                    v=-np.linalg.lstsq(H,gradient,rcond=1.e-14)[0]
                    decrement=-v@gradient
                if decrement<1.e-4:
                    break
                sym=v.copy()
                for block,i,j,w,_ in self.blocks:
                    sym[block]/=np.sqrt(w)
                eig=np.hstack([v[:d]]+[np.linalg.eigvalsh(M) for M in self.matrices(sym)])
                direction=U@v
                delta=-(Z@v)
                step=min(1.,-.97/min(-.01,min(delta),min(eig)))
                while step>1.e-10:
                    change=(direction[d]/mu*step-np.log1p(step*eig).sum()
                            -weight*np.log1p(step*delta).sum())
                    if change<=-.1*step*decrement:
                        y=x+step*direction
                        if min(b-A@y)>0:
                            try:
                                for M in self.matrices(y):
                                    np.linalg.cholesky(M)
                            except np.linalg.LinAlgError:
                                pass
                            else:
                                break
                    step*=.5
                if step<=1.e-10:
                    break
                x=y
            print('stage',stage+1,'sampled bound',x[d],flush=True)
        return x

    def save(self,x,out):
        rows=[[self.N,self.m]]
        values=[round(float(v)*10**14) for v in x]
        rows.append(values[:2*self.m])
        for block,i,j,_,r in self.blocks:
            rows.append([v+2*r*int(a==b) for v,a,b in zip(values[block],i,j)])
        with out.open('x',encoding='ascii') as f:
            for row in rows:
                f.write(' '.join(map(str,row))+'\n')


if __name__=='__main__':
    from threepoint import run
    cli=ArgumentParser(description=__doc__)
    cli.add_argument('out',type=Path)
    cli.add_argument('--points',type=Path)
    spec=cli.add_mutually_exclusive_group()
    spec.add_argument('--small',action='store_true',help='fit the smaller certificate excluding 86')
    spec.add_argument('--size',type=int,choices=(80,81,85,86),default=85)
    opt=cli.parse_args()
    n=86 if opt.small else opt.size
    model=Model({80:12,81:12,85:13,86:9}[n],n)
    default='upper-support.txt' if n==86 else f'upper-support{n}.txt'
    points=opt.points or ROOT/'results'/default
    model.save(model.search(np.loadtxt(points)),opt.out)
    # A sampled bound alone never certifies a polynomial.
    if n in (80,81):
        from thresholds import verify
        verify(opt.out,n)
    else:
        run(opt.out)
