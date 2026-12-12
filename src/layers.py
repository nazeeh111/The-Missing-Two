"""An independent 7-dimensional seed from three layers over 27 vectors."""
from itertools import product
from build import write


def plane():
    # The coefficients represent a+b sqrt(3). The sum of the squared entries is 4.
    return [[2,0], [-1,'0:1'], [-1,'0:-1']]


def neg(a):
    if type(a) is int:
        return -a
    return '0:1' if a=='0:-1' else '0:-1'


def directions():
    vectors = []
    for i in range(3):
        for p,q in product(plane(), repeat=2):
            row = [[0,0] for _ in range(3)]
            row[i] = p
            row[(i+1)%3] = [neg(x) for x in q]
            vectors.append(sum(row, []))
    return vectors


def layers():
    raw = directions()
    return ([v+[h] for v in raw for h in ('0:1','0:-1')]
            + [[neg(x) for x in v]+[0] for v in raw])


if __name__ == '__main__':
    write('layers80', layers()[:-1])
    write('layers81', layers())
