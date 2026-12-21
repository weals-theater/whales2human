"""Check the changed mark law by explicit enumeration, without the path recursion."""
import sys
import unittest
from collections import Counter
from fractions import Fraction
from itertools import product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from paired_marks import chance


class MarkDependence(unittest.TestCase):
    def test_two_gaps_on_small_support(self):
        errors = (-1, 0, 1)
        gap = Counter(b-a for a, b in product(errors, repeat=2))
        for percent in (0, 50, 100):
            mark = Counter((0 if 50*coin < percent else b-a)
                           for a, b, coin in product(errors, errors, (0, 1)))
            valid = total = 0
            for a, b, c, d, e in product(mark, mark, mark, gap, gap):
                count = mark[a]*mark[b]*mark[c]*gap[d]*gap[e]
                total += count
                if abs(b-a+d) <= 2 and abs(c-b+e) <= 2:
                    valid += count
            self.assertEqual(chance(2, percent, width=1), Fraction(valid, total))
            self.assertEqual(chance(0, percent, width=1), 1)
