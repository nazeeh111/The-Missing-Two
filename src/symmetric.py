"""Reproduce the symmetry-constrained numerical path from the polar split.

The input is the constructive witness at the first component's threshold.
An order-32 group reduces 81 normalized vectors to 40 coordinate variables,
plus an epigraph variable. These are proposals only. See cells81.py for proof.
"""
from itertools import product,combinations
from time import process_time
from benchmark import ROOT,np,minimize,unit
from polish import peak
from rigidity import action


# Equal digits mean the same parameter; a dash denotes a fixed zero.
TYPES = [(0,'0000123'),(16,'0101234'),(32,'0101234'),(48,'01---23'),
         (56,'01---23'),(64,'----01-'),(66,'----012'),(68,'01---23'),
         (76,'----012'),(78,'-----01'),(79,'-----01'),(80,'-----01')]


def reduction(X):
    group = [np.array([action(row,a,b,c) for row in np.eye(7)])
             for a,b,c in product(range(4),range(4),range(2))]
    permutations = []
    for g in group:
        products = (X @ g) @ X.T
        if products.max(1).min() < 1-1.e-10:
            raise ValueError('orientation')
        permutations.append(products.argmax(1))
    matrices, params = [], []
    for index, keys in TYPES:
        for q in sorted(set(keys)-{'-'}):
            w = np.array([int(c==q) for c in keys])
            params.append(X[index]@w/(w@w))
            z = np.zeros_like(X)
            for g,p in zip(group,permutations):
                z[p[index]]=w@g
            matrices.append(z)
    T = np.array(matrices).transpose(1,2,0)
    initial = np.array(params)
    if abs(T@initial-X).max()>1.e-12:
        raise ValueError('reduced starting point')
    pairs = sorted(set(min(tuple(sorted([p[i],p[j]])) for p in permutations)
                       for i,j in combinations(range(81),2)))
    def products(pairs):
        H = np.array([T[i].T@T[j] for i,j in pairs])
        return H+H.transpose(0,2,1)
    return T,initial,products([(i,i) for i,_ in TYPES]),products(pairs)


def constraints(H,sign,offset):
    def fun(x):
        z=x[:-1]
        return sign/2*((H@z)@z)+offset(x[-1])
    def jac(x):
        return np.column_stack([sign*(H@x[:-1]),np.repeat(offset(1)-offset(0),len(H))])
    return fun,jac


def run():
    start=process_time()
    X=unit(np.loadtxt(ROOT/'data/orbit7-81.csv',delimiter=','))
    T,z,B,H=reduction(X)
    fn,jn=constraints(B,1,lambda t:-1)
    fi,ji=constraints(H,-1,lambda t:t)
    grad=np.r_[z*0,1]
    result=minimize(lambda x:(x[-1],grad),np.r_[z,peak(unit(T@z))],
                    method='SLSQP',jac=True,
                    constraints=[dict(type='eq',fun=fn,jac=jn),dict(type='ineq',fun=fi,jac=ji)],
                    options={'maxiter':350,'ftol':5.e-14})
    Y=unit(T@result.x[:-1])
    print('variables',len(z),'products',len(H),'iterations',result.nit,
          'peak',peak(Y),'CPU',process_time()-start)
    if not result.success:
        raise ArithmeticError(result.message)
    path=ROOT/'work/symmetric-81.csv'
    path.parent.mkdir(exist_ok=True)
    np.savetxt(path,Y,delimiter=',',fmt='%.17g')


if __name__=='__main__':
    run()
