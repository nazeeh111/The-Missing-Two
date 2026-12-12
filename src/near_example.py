"""A 62-point example whose sign and axis subsets use different orientations."""
from build import hemicube,axes,write


def rows():
    # Interleave signs to scatter the fourteen vacancies over different faces.
    signs=hemicube(7)
    selected=[signs[(29*i)%64] for i in range(50)]
    d=20000
    a,b,c=d*d-1,2*d,d*d+1
    rotated=[(a*x-b*y,b*x+a*y,*(c*z for z in tail)) for x,y,*tail in selected]
    return rotated+list(map(tuple,axes(7)[2:]))


if __name__=='__main__':
    write('near7-62',rows())
