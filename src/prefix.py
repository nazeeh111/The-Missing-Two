"""Check the sorted-coordinate propagation table using exact convex clipping."""
from fractions import Fraction as Q

BOUNDS=[
    (0,Q(2,3),Q(5,3),Q(8,3),Q(11,3)),
    (172,1104,1966,2905,3874),
    (350,1280,2060,3029,4012),
    (464,1382,2081,3079,4072),
    (515,1417,2126,3094,4094),
    (533,1430,2146,3099,4099)]


def clip(vertices,form,rhs):
    sides={x:sum(a*b for a,b in zip(form,x,strict=True))-rhs for x in vertices}
    retained={x for x,c in sides.items() if c<=0}
    for x,c in sides.items():
        if c>=0:
            continue
        for y,d in sides.items():
            if d>0:
                retained.add(tuple((d*a-c*b)/(d-c) for a,b in zip(x,y)))
    return retained


def run():
    from orthants import expansion
    g=expansion(6)
    if g[1]!=7 or min(g[q]-q for q in range(2,33))!=10:
        raise ArithmeticError('binary stability bounds')
    base={(Q(0),)*(7-k)+(Q(1),)*k for k in range(8)}
    m=0
    for i,row in enumerate(BOUNDS):
        l=[0]+[Q(b,1 if i==0 else 1000) for b in row]
        form=[-1,-1]+[l[j]-l[j-1] for j in range(5,0,-1)]
        kept=clip(base,form,Q(7,3))
        cases=(enumerate(BOUNDS[i+1],1) if i+1<len(BOUNDS) else [(7,6096)])
        for j,a in cases:
            v=clip(kept,[1]*j+[0]*(7-j),Q(a,1000))
            if any(sum(t*t for t in x)>=Q(49,9) for x in v):
                raise ArithmeticError((i,j,a))
            m+=1
    if m!=26 or (3*Q(6096,1000))**2<=343*(1-Q(16,100)**2/2)**2:
        raise ArithmeticError('distance transfer')
    print('Orthant stability and 26 prefix cuts verified, distance below 0.16.')


if __name__=='__main__':
    run()
