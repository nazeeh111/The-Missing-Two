"""Compare the manuscript's incidence tables with an independent computation."""
import itertools
import re
from pathlib import Path


def manuscript(name):
    root = Path(__file__).resolve().parents[1]
    # The arXiv bundle keeps the supplement in anc/ and TeX at the top.
    path = root.parent/name if root.name == "anc" and not (root/"paper").exists() else root/"paper"/name
    return path.read_text(encoding="utf-8")


def verify():
    text = manuscript("blocks.tex")
    gen = {0,1,4,5,7,9,10}
    blocks = [{(i+j)%16 for j in gen} for i in range(16)]
    expected = {tuple(sorted(s-{0})) for s in blocks if 0 in s}
    arrays = re.findall(r'\\begin\{array\}[^\n]*\n(.*?)\\end\{array\}',text,re.S)
    edges = list(map(int, re.findall(r'\d+', arrays[0])))
    if len(edges)!=42 or {tuple(edges[i:i+6]) for i in range(0,len(edges),6)}!=expected:
        raise ValueError("link table")
    def sets(z):
        return [set(map(int, item.split(','))) for item in
                re.findall(r'\\\{([\d,]+)\\\}',z)]
    ns = sets(arrays[1])
    if len(ns)!=15:
        raise ValueError("number of complements")
    for j, printed in enumerate(ns, 1):
        real = {k for k in range(1,16) if not any({0,j,k}<=block for block in blocks)}
        if printed!=real:
            raise ValueError(f'complement {j}, expected {real} versus {printed}')
    supports = sets(arrays[-1])
    if len(supports)!=32 or any(len(t)!=3 or not t<=set(range(16)) or
                               any(t<=b for b in blocks) for t in supports):
        raise ValueError('support list')
    if len({pair for t in supports for pair in itertools.combinations(sorted(t),2)})!=96:
        raise ValueError('repeated pair')
    print('Printed 7 links, 15 complements and 32 free supports agree with the proof.')


if __name__ == '__main__':
    verify()
