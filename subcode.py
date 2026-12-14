"""Certify how many input directions can stay fixed at a target cosine.

Rows are rational CSV, normalized exactly. A certificate can also prove where
the maximum first increases as the bound is relaxed. No new points are added.
"""
import argparse
import json
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import lcm
from pathlib import Path

from check import decimal, enclosure
from edits import norm, squared


def read(data):
    """Take both the proof and the exported witness from one input snapshot."""
    rows = {}
    for i, line in enumerate(data.splitlines(), 1):
        row = [Fraction(token) for token in line.decode('ascii').split(',')]
        if len(row) < 2 or (rows and len(row) != len(rows[1])):
            raise ValueError(f'row {i}: expected a common dimension of at least two')
        scale = lcm(*(x.denominator for x in row))
        rows[i] = tuple(int(x * scale) for x in row)
        if not any(rows[i]):
            raise ValueError(f'row {i}: zero direction')
    if not rows:
        raise ValueError('empty input')
    return rows


def scores(rows, *, distances):
    """c -> c |c| is increasing, including for negative cosines."""
    lengths = {i: norm(x) for i, x in rows.items()}
    result = {}
    for i, j in combinations(rows, 2):
        a, b = lengths[i], lengths[j]
        coordinates = zip(rows[i], rows[j], strict=True)
        if distances:
            twice = a + b - norm(x - y for x, y in coordinates)
            key = Fraction(twice * abs(twice), 4 * a * b)
        else:
            dot = sum(x * y for x, y in coordinates)
            key = Fraction(dot * abs(dot), a * b)
        if key == 1:
            raise ValueError(f'duplicate directions {i} and {j}')
        result[i, j] = key
    return result


def partition(rows, pairs, limit):
    """Greedy independent set and clique cover of the conflict graph."""
    bad = {i: set() for i in rows}
    for (i, j), score in pairs.items():
        if score > limit:
            bad[i].add(j)
            bad[j].add(i)
    keep = []
    left = set(rows)
    while left:
        v = min(left, key=lambda i: (len(bad[i] & left), i))
        keep.append(v)
        left.remove(v)
        left -= bad[v]

    # Start a block at each retained row. Assign the most constrained row
    # first, preserving as many choices as possible for all remaining rows.
    blocks = [[i] for i in keep]
    allowed = [bad[i].copy() for i in keep]
    left = set(rows) - set(keep)
    while left:
        choices = {i: [k for k, group in enumerate(allowed) if i in group] for i in left}
        v = min(left, key=lambda i: (len(choices[i]), len(bad[i] & left), i))
        if choices[v]:
            k = min(choices[v], key=lambda k: len((allowed[k] & left) - bad[v]))
            blocks[k].append(v)
            allowed[k] &= bad[v]
        else:
            blocks.append([v])
            allowed.append(bad[v].copy())
        left.remove(v)
    return {'keep': sorted(keep), 'blocks': [sorted(group) for group in blocks]}


def weakest(blocks, pairs):
    return min(((pairs[i, j], i, j) for block in blocks
                for i, j in combinations(sorted(block), 2)), default=None)


def generate(rows, bound, steps):
    pairs = scores(rows, distances=False)
    start = partition(rows, pairs, squared(bound))
    size = len(start['keep'])
    after = None
    for _ in range(steps):
        if len(start['blocks']) != size or size == len(rows):
            break
        limit, _, _ = weakest(start['blocks'], pairs)
        trial = partition(rows, pairs, limit)
        if len(trial['blocks']) == size:
            # Tighten the upper bound while retaining the original witness.
            start['blocks'] = trial['blocks']
        elif len(trial['keep']) == len(trial['blocks']):
            after = trial
            break
        else:
            break
    return {'at': start, 'after': after}


def validate(section, rows, pairs, limit):
    """Check both bounds directly, without running the search."""
    if type(section) is not dict or section.keys() != {'keep', 'blocks'}:
        raise ValueError('expected a witness and a partition')

    def indices(group):
        if (type(group) is not list or not group
                or any(type(i) is not int or i not in rows for i in group)
                or len(set(group)) != len(group)):
            raise ValueError('expected distinct one-based row numbers')
        return sorted(group)

    keep = indices(section['keep'])
    if any(pairs[pair] > limit for pair in combinations(keep, 2)):
        raise ValueError('incompatible retained rows')
    blocks = section['blocks']
    if type(blocks) is not list or sorted(i for g in blocks for i in indices(g)) != sorted(rows):
        raise ValueError('blocks must partition all input rows exactly once')
    edge = weakest(blocks, pairs)
    if edge and edge[0] <= limit:
        raise ValueError('two rows in the same block can coexist')
    return edge


def verify(rows, bound, proof):
    pairs = scores(rows, distances=True)
    edge = validate(proof['at'], rows, pairs, squared(bound))
    keep, blocks = proof['at']['keep'], proof['at']['blocks']
    report = {'bound': str(bound), 'rows': len(rows), 'dimension': len(rows[1]),
              'lower': len(keep), 'upper': len(blocks), 'keep': sorted(keep), 'first': None}
    after = proof['after']
    if after is not None:
        if not edge or len(keep) != len(blocks):
            raise ValueError('the first increase needs an exact starting count and a limiting pair')
        limit, i, j = edge
        validate(after, rows, pairs, limit)
        if len(after['keep']) <= len(keep) or len(after['keep']) != len(after['blocks']):
            raise ValueError('no proved increase at the limiting pair')
        report['first'] = {'pair': [i, j], 'signed_square': str(limit),
                           'cosine': [decimal(t, 36) for t in enclosure(limit, 36)],
                           'size': len(after['keep']), 'keep': sorted(after['keep'])}
    return report


def unique(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError('duplicate certificate field')
    return result


def run(data, bound, *, certificate=None, steps=16):
    if type(bound) not in (int, Fraction) or type(steps) is not int:
        raise ValueError('use an exact rational bound and an integer step limit')
    if not -1 <= bound <= 1 or steps < 0:
        raise ValueError('bound must be in [-1,1] and steps must be nonnegative')
    rows = read(data)
    header = {'format': 'fixed-rows-1', 'sha256': sha256(data).hexdigest(), 'bound': str(bound)}
    if certificate is None:
        proof = {**header, **generate(rows, bound, steps)}
    else:
        proof = json.loads(certificate, object_pairs_hook=unique)
        if (type(proof) is not dict or proof.keys() != header.keys() | {'at', 'after'}
                or any(proof[k] != v for k, v in header.items())):
            raise ValueError('certificate must match this format, input SHA-256 and bound')
    report = verify(rows, bound, proof)
    report['sha256'] = header['sha256']
    return proof, report


def describe(report):
    low, high, first = report['lower'], report['upper'], report['first']
    print(f"Fixed rows at cosine <= {report['bound']} ({report['rows']} input rows)")
    if low == high:
        print(f"Maximum {low}, minimum deletions {report['rows'] - low}")
    else:
        print(f'Undecided: maximum between {low} and {high}')
    print('Retain (1-based)', *report['keep'])
    if first:
        print(f"First increase to {first['size']} at the cosine of rows {first['pair']}")
        print('Threshold in', *first['cosine'])
    elif low < report['rows']:
        print('First increase unproved.')


def main():
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument('file', type=Path, help='rational directions, one per CSV row')
    p.add_argument('--bound', required=True, help='maximum cosine, e.g. 3/7')
    mode = p.add_mutually_exclusive_group()
    mode.add_argument('--verify', type=Path, help='replay a certificate without searching')
    mode.add_argument('--steps', type=int, help='maximum threshold refinements (default 16, 0 for count only)')
    output = p.add_mutually_exclusive_group()
    output.add_argument('--certificate', type=Path, help='write a new JSON proof')
    output.add_argument('--out', type=Path, help='write retained rows at the target to a new CSV')
    output.add_argument('--out-after', type=Path, help='write retained rows at the first increase')
    p.add_argument('--json', action='store_true', help='machine-readable summary including exact threshold')
    args = p.parse_args()
    try:
        data = args.file.read_bytes()
        proof, report = run(data, Fraction(args.bound),
                            certificate=args.verify.read_bytes() if args.verify else None,
                            steps=16 if args.steps is None else args.steps)
        if args.certificate:
            with args.certificate.open('x', encoding='ascii') as f:
                json.dump(proof, f, indent=2)
                f.write('\n')
        if args.out or args.out_after:
            section = report['first'] if args.out_after else report
            if not section:
                raise ValueError('no first increase certified')
            lines = data.splitlines()
            with (args.out or args.out_after).open('xb') as f:
                f.writelines(lines[i - 1] + b'\n' for i in section['keep'])
    except (ValueError, OSError, ZeroDivisionError, RecursionError) as e:
        p.error(str(e))
    if args.json:
        print(json.dumps(report))
    else:
        describe(report)
    return 0 if report['lower'] == report['upper'] else 3


if __name__ == '__main__':
    raise SystemExit(main())
