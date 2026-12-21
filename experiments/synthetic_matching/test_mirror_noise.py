"""Exhaustive checks on a small discrete error law."""
import sys
import unittest
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from mirror_noise import probability, extends_on_all_direct
from odds_gate import ratio


class MirrorNoise(unittest.TestCase):
    def test_two_intervals_and_three_mark_laws(self):
        errors = (-1, 0, 1)
        gap = Counter(y-x for x, y in product(errors, repeat=2))
        for percent in (0, 50, 100):
            mark = Counter(0 if 50*coin < percent else b-a
                           for a, b, coin in product(errors, errors, (0, 1)))
            counts = Counter()
            for x, y, z, u, v in product(mark, mark, mark, gap, gap):
                peak = max(abs(u+y-x), abs(v+z-y))
                counts[peak] += mark[x]*mark[y]*mark[z]*gap[u]*gap[v]
            for limit in range(7):
                exact = Fraction(sum(c for r, c in counts.items() if r <= limit), sum(counts.values()))
                self.assertEqual(probability(2, percent, limit, width=1), exact)

    def test_transfer_on_balanced_input(self):
        for gaps in (3, 5, 11, 23, 47, 95):
            self.assertEqual(extends_on_all_direct(gaps), ratio(12, (gaps,)*12)[0])
