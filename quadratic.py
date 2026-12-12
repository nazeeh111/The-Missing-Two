"""Independent exact verifier for pairs a:b representing a + b sqrt(D).
Each row is divided by its positive length. The proposed squared maximum
is P/(Q + R sqrt(D)). Verify all pairs and at least one equality.
"""
from pathlib import Path


def check(path, n, d, D, P, Q, R=0):
    return verify_rows(Path(path).read_text(encoding="ascii").splitlines(), n,d,D,P,Q,R)


def verify_rows(lines, n, d, D, P, Q, R=0):
    def entry(s):
        x, *y = s.split(':')
        if len(y) > 1:
            raise ValueError("bad field element")
        return int(x), int(y[0]) if y else 0

    def mul(u, v):
        a, b = u
        c, e = v
        return (a*c + D*b*e, b*c + a*e)

    def dot(u, v):
        return tuple(map(sum, zip(*(mul(x, y) for x, y in zip(u, v)))))

    def sign(u, v=(0, 0)):
        a, b = u[0]-v[0], u[1]-v[1]
        if b < 0:
            return -sign((-a, -b))
        if a < 0:
            return (b*b*D > a*a) - (b*b*D < a*a)
        return int(a > 0 or b > 0)

    if P <= 0 or sign((Q, R), (P, 0)) <= 0:
        raise ValueError("expected a cosine strictly between zero and one")
    data = [[entry(s) for s in line.split(',')] for line in lines]
    if len(data) != n or any(len(u) != d for u in data):
        raise ValueError("shape")
    lens = [dot(u, u) for u in data]
    if any(sign(a) <= 0 for a in lens):
        raise ValueError("zero vector")
    hits = []
    for i, u in enumerate(data):
        for j in range(i):
            t = dot(u, data[j])
            if sign(t) <= 0:
                continue
            z = sign(mul((Q, R), mul(t, t)), mul((P, 0), mul(lens[i], lens[j])))
            if z > 0:
                raise ValueError(f"bound exceeded at {j+1}, {i+1}")
            if z == 0:
                hits.append((j+1, i+1))
    if not hits:
        raise ValueError("claimed maximum not attained")
    # The verified upper bound is below one, so no normalized rows coincide.
    return hits


CASES = {
    'layers80': (80, 7, 3, 25, 121), 'layers81': (81, 7, 3, 25, 121),
    'split6': (46, 6, 11, 11, 36), 'cycle6': (56, 6, 11, 11, 36),
    'split7': (80, 7, 13, 13, 49), 'cycle7': (92, 7, 13, 13, 49),
    'fixed7': (80, 7, 7, 1, 13, -4),
    'split8': (146, 8, 3, 1, 4), 'cycle8': (160, 8, 3, 1, 4),
}

if __name__ == '__main__':
    for name, config in CASES.items():
        pairs = check(Path(__file__).parent / 'data' / (name+'.csv'), *config)
        print(f'{name}: {config[0]} distinct, {len(pairs)} contacts, e.g. {pairs[0]}')
