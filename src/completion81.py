"""A robust five-cap cover for the deformed 24-cell frames."""
from fractions import Fraction as Q
from hashlib import sha256
from math import isqrt
from pathlib import Path
from decimal import Decimal,localcontext
from cells81 import M,S,R,ROOT,check,require
from fan import suggest, verify, grid

FAN=ROOT/'data/fans/cells.gz'


def cover(Z):
    # Common integer scale M. Use 12-place approximations to the extra triangle.
    theta=round(Q(isqrt(3*10**48),2*10**24)*M)
    labels=[[0]*4+[i*theta,M//2,0] for i in (-1,1)]+[[0]*5+[-M,0]]
    poles=[[0]*6+[i*M] for i in (1,-1)]
    B=[]
    for i,row in enumerate(Z+labels+poles):
        denom=5405 if i<78 else (8781 if i<81 else (9201 if i==81 else 9501))
        def jitter(j):
            return int(sha256(f'cells-{i}-{j}'.encode('ascii')).hexdigest()[:10],16)%20001-10000
        B.append([round(Q(y*10000,denom))+jitter(j) for j,y in enumerate(row)])
    return B


def parameters(centre):
    t,h,a,x,y,p,b,u,v,w,c,r,d=[Q(z,S) for z in centre]
    # At any point of the containing parameter box the exact proof bounds hold.
    delta=Q(1,10000)+Q(1,R)
    for value,lo,hi in ((h,'.369','.370'),(a,'.520','.521'),
                        (p,'.368','.369'),(b,'-.518','-.517'),
                        (w,'.434','.436'),(c,'-.050','-.048'),
                        (r,'.736','.737'),(d,'-.526','-.525'),
                        (x,'.431','.432'),(y,'.298','.299')):
        require(Q(lo)<value-delta<value+delta<Q(hi),'parameter interval')
    # Check the stated small scalar endpoint for the isolated system.
    require(Q('0.52579069786764502346483976788974249065')**2 <
            (-d-Q(1,R))**2*((x-Q(1,R))**2+(y-Q(1,R))**2)/
            ((x+Q(1,R))**2+(y+Q(1,R))**2+(b-d+Q(2,R))**2)
            and (-d+Q(1,R))**2*((x+Q(1,R))**2+(y+Q(1,R))**2)/
            ((x-Q(1,R))**2+(y-Q(1,R))**2+(b-d-Q(2,R))**2) <
            Q('0.52579069786764502346483976788974249067')**2,'second threshold')
    require(Q('0.52015451183929130170032820920046983308')<a-Q(1,R) and
            a+Q(1,R)<Q('0.52015451183929130170032820920046983309'),'first threshold')


def audit(centre,Z,build=False,path=FAN):
    parameters(centre)
    B=cover(Z)
    if build:
        suggest(B,path,M)
    n,r,lo,hi,pair=verify(B,path,M)
    print('Five-cap cover',n,r,grid(lo),grid(hi,True),flush=True)
    require((n,r)==(12716,44506) and lo>Q('1.0037')**2,'printed cover bounds')
    require(3*Q(10003,M)<Q(1,10**6),'normal error')
    require(2*Q('.878')**2-1>Q('.54'),'cap radius')
    require(Q('.5404')/Q('.5405')+Q(1,10**6)<1 and
            Q('.95')/Q('.9501')+Q(1,10**6)<1,'error transfer')


def files(write=False):
    z=[Q(a) for a in (ROOT/'data/parameters81.txt').read_text().splitlines()]
    with localcontext() as ctx:
        ctx.prec=85
        t,h,a,x,y,p,b,u,v,w,c,r,d=[Decimal(q.numerator)/Decimal(q.denominator) for q in z]
        rho=x*x+y*y
        factor=(rho+(b-d)**2).sqrt()
        row=[(b-d)*x/(rho.sqrt()*factor),(b-d)*y/(rho.sqrt()*factor)]+[Decimal(0)]*4
        row.append(-rho.sqrt()/factor)
        full=(ROOT/'data/cells7-81.csv').read_text()+'0,0,0,0,0,0,1\n'
        for n,s in [(82,full),(83,full+','.join(f'{q:.32f}' for q in row)+'\n')]:
            file=ROOT/f'data/cells7-{n}.csv'
            if write:
                file.write_text(s,encoding='ascii')
            require(file.read_text()==s,file)


if __name__=='__main__':
    from argparse import ArgumentParser
    p=ArgumentParser(description=__doc__)
    p.add_argument('--build',action='store_true')
    p.add_argument('--write',action='store_true')
    p.add_argument('--fan',type=Path,default=FAN)
    args=p.parse_args()
    x,Z,_=check()
    files(args.write)
    audit(x,Z,args.build,args.fan)
