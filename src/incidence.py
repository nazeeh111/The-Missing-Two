"""Small integer audit of all incidence hypotheses in the dimension 16 proof."""
from collections import Counter
from itertools import combinations as choose
from pathlib import Path


def require(ok):
    if not ok:
        raise ArithmeticError('incidence check failed')


def distance(j, k):
    return min((j-k) % 16, (k-j) % 16)


def run():
    base = Path(__file__).resolve().parents[1] / 'data'
    def rows(name):
        return [tuple(map(int, l.split(','))) for l in
                (base / (name+'.csv')).read_text().splitlines()]
    core = rows('core16')
    def support(x):
        return frozenset(i for i, y in enumerate(x) if y)
    blocks = Counter(support(x) for x in core)
    require(len(blocks) == 16 and set(blocks.values()) == {64})
    require(len(set(core)) == 1024 and all(len(x) == 16 and set(x) <= {-1,0,1}
             and len(support(x)) == 7 and x.count(-1)%2 == 0 for x in core))
    require(max(len(a & b) for a, b in choose(blocks, 2)) == 3)
    V = set(range(16))
    for i in V:
        link = [b - {i} for b in blocks if i in b]
        deg = {j:sum(j in b for b in link) for j in V-{i}}
        require(len(link) == 7 and Counter(deg.values()) == {2:3, 3:12})
        for j, d in deg.items():
            non = V - {i} - set().union(*(b for b in link if j in b))
            require(len(non) == (4 if d == 2 else 2))
            require(all(any({a,b} <= e for e in link) for a,b in choose(non,2)))
            if d == 2:
                require(any(len(non & e) >= 3 for e in link))
    free = {frozenset(t) for t in choose(V,3) if not any(set(t) <= b for b in blocks)}
    def costs(t):
        return [distance(a,b) for a,b in choose(t,2)]
    require(all(sum(z in (2,3) for z in costs(t)) == 1 for t in free))
    print('free triples by cyclic distances:', sorted(Counter(
        tuple(sorted(costs(t))) for t in free).items()))
    rows16 = rows('triples16')
    require(rows16[:1024] == core and len(rows16) == 1280)
    used = {}
    require(len(set(rows16)) == 1280)
    for x in rows16[1024:]:
        require(len(x) == 16 and set(x) <= {-1,0,1} and support(x) in free)
        for a,b in choose(sorted(support(x)), 2):
            k = (a,x[a],b,x[b])
            require(used.setdefault(k, support(x)) == support(x))
    require(sum(distance(a,b) in (2,3) for a,_,b,_ in used) == 128)
    require(rows('axes16')[:1024] == core)
    require(set(rows('axes16')[1024:]) == {
        tuple(s*int(i==j) for j in V) for i in V for s in (-1,1)})
    print('All 16 links, 240 ordered column pairs and 128 marked signed pairs verified.')


if __name__ == '__main__':
    run()
