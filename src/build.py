"""Generate directions from mathematical formulas. No input tables are used."""
from itertools import combinations, product
from math import prod
from pathlib import Path

OUT = Path(__file__).resolve().parents[1] / 'data'


def hemicube(n):
    return [list(u) + [prod(u)] for u in product((-1, 1), repeat=n-1)]


def axes(n, start=0):
    return [[s * (j == i) for j in range(n)]
            for i in range(start, n) for s in (-1, 1)]


def split(n, count, eight=False):
    """Replace both signs of each of the first count axes by two points each."""
    rows = hemicube(n) + axes(n, count)
    for i in range(count):
        for s, t in product((-1, 1), repeat=2):
            u = [0] * n
            # Entries p:q stand for p + q sqrt(D).
            u[i] = f'0:{s}' if eight else f'{s}:{s}'
            u[(i+1) % n] = t if eight else f'{-t}:{t}'
            rows.append(u)
    return rows


def insert():
    rows = hemicube(7) + axes(7)
    for s in (-1, 1):
        rows.append([s, s, f'{-2*s}:{s}', 0, 0, 0, 0])
    return rows


def pairs(n):
    rows = []
    for i, j in combinations(range(n), 2):
        for s, t in product((-1, 1), repeat=2):
            u = [0] * n
            u[i], u[j] = s, t
            rows.append(u)
    return rows


def write(name, vectors):
    (OUT / (name + '.csv')).write_text(
        ''.join(','.join(map(str, v)) + '\n' for v in vectors), encoding='ascii')


if __name__ == '__main__':
    for d in (6, 7, 8):
        write(f'base{d}', hemicube(d) + axes(d))
        write(f'split{d}', split(d, 1, d == 8))
        write(f'cycle{d}', split(d, d, d == 8))
    write('fixed7', insert())
    write('roots8', hemicube(8) + pairs(8))
