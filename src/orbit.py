"""Symmetric coordinates inferred from the numerical 68-point component."""
from itertools import product
from math import prod

START = '0.45254380912131598, 0.98394165388370736, 0.17849039680776851, 0.36995141264721637, 0.26604401064458910, -0.49487407065008604, -0.53821965352365053, 0.16124318888724018, 0.43218146038229116, 0.43380456967425784, 0.11885946201852196, 0.22486165708212622, 0.74187606791209759, 0.67053673731014241, 0.00061949717844766, 0.74236754851321929, -0.13386820391864729, 0.65648284584905103, 0.73791115891278658, 0.67489786008846453, 0.73740929058564042, -0.13572236704941271, 0.66166984005657015'


def orbits(x):
    t,c,s,h,a,b,d,e,k,l,m,n,r,p,q,u,v,w,f,g,i,j,o=x
    def rotation(z):
        a,b,d,e=z
        return [c*a+s*b,c*b-s*a,c*d+s*e,c*e-s*d]
    signs=list(product((1,-1),repeat=4))
    axes=[[s*int(k==i) for k in range(4)] for i in range(4) for s in (1,-1)]
    return [
        [[h*b0 for b0 in z]+[-h*prod(z),a,b] for z in signs],
        [[h*b0 for b0 in rotation(z)]+[-h*prod(z),d,e] for z in signs],
        [[k*b0 for b0 in rotation(z)]+[l*prod(z),m,n] for z in signs],
        [[r*b0 for b0 in z]+[0,p,q] for z in axes],
        [[u*b0 for b0 in rotation(z)]+[0,v,w] for z in axes],
        [[0]*4+[b0*f,g,0] for b0 in (1,-1)],
        [[0]*4+[b0*i,j,o] for b0 in (1,-1)]]


def extras():
    points=[]
    for j in (0,1):
        a,b=817505,-147840
        for _ in range(4):
            z=[0]*4
            z[2*j:2*j+2]=a,b
            points.append(z+[0,-387342,-399745])
            a,b=-b,a
    return points+[[0]*4+[h,-3132,-3840] for h in (8686,-8686)]+[
        [0]*5+[-144,-990], [0]*5+[629,778]]
