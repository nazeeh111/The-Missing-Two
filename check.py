#!/usr/bin/env python3
"""Standalone verifier for decimal or integer directions. Standard library only."""
import argparse
from fractions import Fraction
from math import isqrt, lcm


def inspect(path, d, n, unit_tolerance=None):
    rows = []
    with open(path, encoding="ascii") as f:
        for i, line in enumerate(f, 1):
            row = [Fraction(z) for z in line.split(',')]
            if len(row) != d:
                raise ValueError(f"row {i}: expected {d} entries")
            scale = lcm(*(x.denominator for x in row))
            z = [int(x * scale) for x in row]
            q = sum(x*x for x in z)
            if q == 0:
                raise ValueError(f"row {i}: zero")
            if unit_tolerance is not None and abs(q-scale**2) > unit_tolerance * scale**2:
                raise ValueError(f"row {i}: squared norm outside tolerance")
            rows.append((z, q))
    if len(rows) != n or n < 2:
        raise ValueError(f"expected {n} points, found {len(rows)}")
    # Directions mean z/sqrt(q), exactly. Preserve signs before squaring.
    # Compare fractions by cross multiplication. Form the reduced fraction
    # only once, even when there are millions of input pairs.
    top, bottom, contacts, witness = 0, 1, 0, None
    for i, (u, a) in enumerate(rows):
        for j in range(i):
            v, b = rows[j]
            dot = sum(x*y for x, y in zip(u, v))
            if dot > 0 and dot*dot == a*b:
                raise ValueError(f"duplicate directions {j+1} and {i+1}")
            u_num, u_den = dot*abs(dot), a*b
            delta = u_num*bottom - top*u_den
            if witness is None or delta>0:
                top, bottom = u_num, u_den
                contacts, witness = 1, (j+1, i+1)
            elif delta==0:
                contacts += 1
    return Fraction(top,bottom), contacts, witness


def enclosure(key, places=22):
    """Outward rational endpoints for the inverse of t -> t |t|."""
    scale = 10**places
    p, q = abs(key.numerator) * scale**2, key.denominator
    r = isqrt(p // q)
    s = r + int(r*r*q != p)
    if key < 0:
        r, s = -s, -r
    return Fraction(r, scale), Fraction(s, scale)


def decimal(x, digits=22):
    m = abs(x) * 10**digits
    if m.denominator != 1:
        raise ValueError("nonterminating decimal at given precision")
    s = str(int(m)).zfill(digits+1)
    return ('-' if x < 0 else '') + s[:-digits] + '.' + s[-digits:]


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('file')
    p.add_argument('dimension', type=int)
    p.add_argument('size', type=int)
    p.add_argument('--unit-tolerance', type=Fraction, help='check raw squared norms too')
    p.add_argument('--bound', type=Fraction, help='upper bound on normalized cosine')
    p.add_argument('--equal', type=Fraction, help='require exact normalized cosine')
    p.add_argument('--signed-square', type=Fraction, help='require max cosine times its absolute value')
    a = p.parse_args()
    v, count, pair = inspect(a.file, a.dimension, a.size, a.unit_tolerance)
    if a.signed_square is not None and v != a.signed_square:
        raise SystemExit('signed square test failed')
    for t, exact in [(a.bound, False), (a.equal, True)]:
        if t is not None and (v > t*abs(t) or (exact and v != t*abs(t))):
            raise SystemExit("cosine test failed")
    print(f"{a.size} distinct unit directions in R^{a.dimension}, {a.size*(a.size-1)//2} pairs")
    print("max cosine in", *(decimal(x) for x in enclosure(v)))
    print(f"signed square {v}, {count} maximizing pair(s), witness {pair} (1-based)")
