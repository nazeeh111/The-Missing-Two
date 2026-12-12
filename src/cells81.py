"""An algebraic 81-point code from the three frames of the 24-cell.

Coordinates in column six are stored multiplied by sqrt(3). Each vector
is linear in the parameters. We multiply all dot products by three.
"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod,isqrt
from pathlib import Path
import sys

from algebraic import Poly, require, inner, isolate, S, M, R

ROOT=Path(__file__).resolve().parents[1]
SEED = '0.4529205371400786,0.3698241010466737,0.5201545118392913,0.4318385804856534,0.2987587895971360,0.3683327903557539,-0.5173250359462986,0.5018440085233122,0.3476417815251448,0.4349080853214541,-0.0490119929941301,0.7366161339929682,-0.5258601476200726'


def shell(x,y,z,a):
    for v in product((1,-1),repeat=4):
        row=[]
        for i in (0,2):
            row.extend([x*v[i],y*v[i]] if v[i]==v[i+1] else [y*v[i],-x*v[i]])
        yield row+[-prod(v)*z,z,a]
    for i in range(4):
        for s in (1,-1):
            row=[0]*4
            row[i]=s*(x+y)
            row[i^1]=s*(y-x if i%2==0 else x-y)
            yield row+[0,-2*z,a]


def triangle(r,d):
    return [[0]*4+[r,-r,d],[0]*4+[-r,-r,d],[0]*5+[2*r,d]]


def form(z):
    t,h,a,x,y,p,b,u,v,w,c,r,d=z
    return (list(shell(h,h,h,a))+list(shell(x,y,p,b))+list(shell(u,v,-w,c))
            +triangle(2*h,a)+triangle(r,d))


def dot3(x,y):
    return sum((1 if j==5 else 3)*u*v for j,(u,v) in enumerate(zip(x,y,strict=True)))


def system():
    z=[Poly({(i,):1}) for i in range(13)]
    t,h,a,x,y,p,b,u,v,w,c,r,d=z
    X=[[Poly(x) for x in row] for row in form(z)]
    norms=[dot3(X[j],X[j])-3 for j in (0,24,48,75)]
    contacts=[
        4*h*h+3*a*a,
        6*h*(x+y)+4*h*p+3*a*b,
        6*h*u+2*h*w+3*a*c,
        8*h*r+3*a*d,
        3*(x*x+y*y)-2*p*p+3*b*b,
        6*(x*u+y*v)-4*p*w+3*b*c,
        3*(x*u+y*v+x*v-y*u)+2*p*w+3*b*c,
        2*p*r+3*b*d,
        4*w*r+3*c*d]
    return norms+[f-3*t for f in contacts],X,z


def check(*,write=False):
    equations,X,z=system()
    centre=isolate(equations,write,SEED,'parameters81.txt')
    t,h,a,x,y,p,b,u,v,w,c,r,d=z
    require(all(dot3(y,y)-3 in equations[:4] for y in X),'norm identities')
    edges=[]
    for i,j in combinations(range(78),2):
        q=dot3(X[i],X[j])-3*t
        if q in equations[4:]:
            edges.append((i,j))
        else:
            require(q.weight()<=100 and 10000*q.value(centre)<-9*S**4,('inactive pair',i,j))
    degrees=[sum(i in e for e in edges) for i in range(78)]
    require(len(edges)==627 and degrees==[21]*24+[16]*24+[10]*24+[17]*3+[25]*3,
            ('contacts',len(edges),degrees))
    require(Q('0.45292053714007857621203894912663764235')<Q(centre[0],S)-Q(1,R) and
            Q(centre[0],S)+Q(1,R)<Q('0.45292053714007857621203894912663764236'),
            'root interval')
    # The final three rows use the same plane as the two triangles.
    # In our column convention an unnormalized representative has norm 2/sqrt(3).
    for e in triangle(-1,0):
        require(dot3(e,e)==4,'extra norm')
        for row in X:
            f=dot3(e,row)
            require(f.weight()<=100 and f.value(centre)<Q(149,100)*S**4,'extra product')
    require(Q(1491,1000)**2 < 12*Q(431,1000)**2,'slack bound')
    require(all(dot3(x,y)==-2 for x,y in combinations(triangle(-1,0),2)),'triangle')
    require(all(t.weight()<=4 and all(len(a)==1 for a in t) for row in X for t in row),'coordinate size')
    # The stored sixth coordinate may have coefficient four before division.
    require(Q(4,R)+Q(10,10**90)<Q(1,2*M),'coordinate transfer')
    # The numerical representatives are separately checked after normalization.
    # The 10^-12 rounding of each core entry differs from the exact one by <10^-12.
    def rows(scale):
        sqrt3=Q(isqrt(3*10**180),10**90)
        Z=[[round(Q(t.value(centre)*scale,S**4)/(sqrt3 if j==5 else 1))
            for j,t in enumerate(row)] for row in X]
        Z.extend([[round(Q(t*scale,2)*(1 if j==5 else sqrt3))
                   for j,t in enumerate(row)] for row in triangle(-1,0)])
        return Z
    def token(v):
        return ('-' if v<0 else '')+f'{abs(v)//10**32}.{abs(v)%10**32:032d}'
    csv=''.join(','.join(map(token,row))+'\n' for row in rows(10**32))
    files={'parameters81.txt':''.join(str(Q(v,S))+'\n' for v in centre),
           'cells7-81.csv':csv,'cells7-78.csv':''.join(csv.splitlines(keepends=True)[:78])}
    for name,data in files.items():
        path=ROOT/'data'/name
        if write:
            path.write_text(data,encoding='ascii')
        require(path.read_text(encoding='ascii')==data,name)
    print('Certified 13 equations, 78 active points, 627 contacts and a slack triangle.',flush=True)
    return centre,rows(M)[:78],edges


if __name__=='__main__':
    check(write='--write' in sys.argv)
