"""Independent cyclic formula for the public 16-dimensional subcode and completions."""
from build import axes, hemicube, write

SUPPORT = (0, 1, 4, 5, 7, 9, 10)


def embed(i, offsets, values):
    row = [0]*16
    for j, x in zip(offsets, values, strict=True):
        row[(i+j) % 16] = x
    return row


def core():
    return [embed(i, SUPPORT, v) for i in range(16) for v in hemicube(7)]


FREE_PACKING = (
    (0, 1, 2), (0, 3, 7), (0, 4, 13), (0, 5, 8),
    (0, 9, 12), (0, 14, 15), (1, 3, 9), (1, 4, 8),
    (1, 5, 14), (1, 7, 15), (1, 10, 13), (2, 3, 4),
    (2, 5, 9), (2, 6, 15), (2, 10, 12), (2, 11, 14),
    (3, 5, 10), (3, 6, 14), (3, 8, 11), (3, 12, 15),
    (4, 5, 6), (4, 7, 11), (4, 12, 14), (5, 7, 12),
    (5, 13, 15), (6, 8, 12), (6, 9, 13), (7, 8, 9),
    (7, 10, 14), (8, 10, 15), (9, 10, 11), (11, 12, 13),
)


def triples():
    from itertools import product
    for support in FREE_PACKING:
        for v in product((-1, 1), repeat=3):
            yield embed(0, support, v)


if __name__ == '__main__':
    write('core16', core())
    write('axes16', core()+axes(16))
    write('triples16', core()+list(triples()))
