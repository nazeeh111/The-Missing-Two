"""Finite optimality, exact first jumps and the limits of clique covers."""
import json
import random
import subprocess
import sys
import tempfile
import unittest
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from unittest.mock import patch

import check
import subcode

ROOT = Path(__file__).resolve().parents[1]
TARGET = Q(3, 7)
AXES = b'1,0\n-1,0\n0,1\n0,-1\n'
CYCLE = b'10,0\n3,9\n-8,6\n-8,-6\n3,-9\n'


class Subcodes(unittest.TestCase):
    def test_published_witnesses_and_robustness(self):
        for name, count, jump, pair, radius in [
            ('orbit7-80', 27, 29, [65, 77], Q(1, 2100)),
            ('cells7-81', 30, 31, [69, 78], Q(1, 83)),
        ]:
            path = ROOT / 'data' / f'{name}.csv'
            data = path.read_bytes()
            saved = (ROOT / 'docs/subcodes' / f'{name}.json').read_bytes()
            with patch.object(subcode, 'generate', side_effect=AssertionError('searched')):
                proof, report = subcode.run(data, TARGET, certificate=saved)
            self.assertEqual(subcode.run(data, TARGET), (proof, report))
            self.assertEqual((report['lower'], report['upper']), (count, count))
            first = report['first']
            self.assertEqual((first['size'], first['pair']), (jump, pair))
            threshold = Q(first['signed_square'])
            maximum, _, _ = check.inspect(path, 7, report['rows'])
            self.assertLess((TARGET + 2 * radius) ** 2, threshold)
            self.assertLess(threshold, maximum)
            self.assertLess(maximum, Q(1, 4))  # chord distance > 1
            self.assertLess(2 * radius, 1)
            lo, hi = map(Q, first['cosine'])
            self.assertLessEqual(lo**2, threshold)
            self.assertLessEqual(threshold, hi**2)
            self.assertLess(hi**2, maximum)
            if name == 'cells7-81':
                # Identical 31-place enclosures, touching at 32 places.
                self.assertEqual(check.enclosure(threshold, 31), check.enclosure(maximum, 31))
                self.assertEqual(check.enclosure(threshold, 32)[1], check.enclosure(maximum, 32)[0])

    def test_equality_sign_orientation_and_budget(self):
        base = (ROOT / 'data/base7.csv').read_bytes()
        report = subcode.run(base, TARGET)[1]
        self.assertEqual((report['lower'], report['upper'], report['first']), (78, 78, None))
        self.assertEqual(subcode.run(AXES, Q(-1))[1]['first']['size'], 4)
        self.assertEqual(subcode.run(AXES, Q(0))[1]['lower'], 4)
        self.assertIsNone(subcode.run(AXES, Q(-1, 2), steps=0)[1]['first'])
        data = b'3/2,0\n-0.03,0.04\n'
        self.assertEqual(subcode.run(data, Q(-3, 5))[1]['lower'], 2)
        first = subcode.run(data, Q('-0.600000000000000001'))[1]['first']
        self.assertEqual(first['signed_square'], '-9/25')

    def test_invalid_input(self):
        for data in [b'', b'1\n', b'0,0\n', b'1,0\n1,1,0\n', b'1,2\n.5,1\n', b'NaN,1\n']:
            with self.subTest(data=data), self.assertRaises(ValueError):
                subcode.run(data, 1)
        for bound in (Q(101, 100), -2, 0.0):
            with self.assertRaises(ValueError):
                subcode.run(AXES, bound)

    def test_replay_rejects_wrong_input_incomplete_or_false_proofs(self):
        proof, _ = subcode.run(AXES, -1)
        saved = json.dumps(proof)
        for data, bound, blob in [
            (AXES + b'1,1\n', -1, saved), (AXES, 0, saved),
            (AXES, -1, '{"at":false,' + saved[1:]), (AXES, -1, '[]'),
        ]:
            with self.assertRaises(ValueError):
                subcode.run(data, bound, certificate=blob)
        for phase, field, value in [
            ('at', 'keep', [True, 2]), ('at', 'keep', [1, 3]),
            ('at', 'blocks', [[1, 3], [2]]), ('at', 'blocks', [[1, 3], [2, 3, 4]]),
            ('at', 'blocks', [[1, 2], [3, 4]]), ('at', 'blocks', [[1, 3], [2, 4], []]),
            ('after', 'keep', [1, 2]), ('after', 'keep', [1, 2, 3, 5]),
            ('after', 'blocks', [[1], [2], [3, 4]]), ('after', 'size', 5),
        ]:
            altered = deepcopy(proof)
            altered[phase][field] = value
            with self.subTest(value=value), self.assertRaises(ValueError):
                subcode.run(AXES, -1, certificate=json.dumps(altered))

    def test_against_exhaustive_subsets(self):
        # Distinct rational points on the unit circle. Compare actual dot
        # products (not signed squares) over every subset of each sample.
        rng = random.Random(78)
        for _ in range(60):
            slopes = [Q(t, 3) for t in rng.sample(range(-8, 9), 7)]
            points = [((1 - x*x) / (1 + x*x), 2*x / (1 + x*x)) for x in slopes]
            data = ''.join(f'{x},{y}\n' for x, y in points).encode()
            limit = Q(rng.randint(-8, 8), 8)
            def maximum_cosine(group):
                return max((x*u + y*v for (x, y), (u, v) in combinations(group, 2)),
                           default=Q(-1))

            best = [-1] + [min(map(maximum_cosine, combinations(points, k)))
                           for k in range(1, len(points) + 1)]
            maximum = max(k for k, score in enumerate(best) if score <= limit)
            r = subcode.run(data, limit)[1]
            self.assertLessEqual(r['lower'], maximum)
            self.assertLessEqual(maximum, r['upper'])
            if r['first']:
                at = best[maximum + 1]
                self.assertEqual(Q(r['first']['signed_square']), at * abs(at))
                self.assertEqual(r['first']['size'], max(i for i, s in enumerate(best) if s <= at))

    def test_cli_gap_and_exclusive_export(self):
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / 'cycle.csv'
            source.write_bytes(CYCLE)
            cmd = [sys.executable, '-BS', str(ROOT / 'subcode.py'), str(source),
                   '--bound', '0', '--json', '--out']
            target = Path(tmp) / 'kept.csv'
            result = subprocess.run([*cmd, str(target)], capture_output=True, check=False)
            self.assertEqual(result.returncode, 3, result.stderr)
            report = json.loads(result.stdout)
            self.assertEqual((report['lower'], report['upper'], report['first']), (2, 3, None))
            self.assertLessEqual(check.inspect(target, 2, 2)[0], 0)
            for flag, filename in [('--out', source), ('--out-after', Path(tmp) / 'missing.csv')]:
                error = subprocess.run([*cmd[:-1], flag, str(filename)], capture_output=True, check=False)
                self.assertEqual(error.returncode, 2)
                self.assertNotIn(b'Traceback', error.stderr)
            self.assertEqual(source.read_bytes(), CYCLE)
            self.assertFalse((Path(tmp) / 'missing.csv').exists())


if __name__ == '__main__':
    unittest.main()
