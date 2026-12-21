"""Small, fully enumerable models to check the exact probability calculation."""
import sys
import unittest
from collections import Counter
from fractions import Fraction
from itertools import pairwise, product
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from length_gate import lower_tail, survival


class PathCounts(unittest.TestCase):
    def test_exhaustive_two_gaps(self):
        # Errors on 3 marks and 2 gaps on each recorder. No triangular weights here.
        peaks = Counter()
        for errors in product((-1, 0, 1), repeat=10):
            x, y, z, g, h = [u-v for u, v in zip(errors[:5], errors[5:], strict=True)]
            peaks[max(abs(g+y-x), abs(h+z-y))] += 1
        for t in range(8):
            n = sum(c for peak, c in peaks.items() if peak <= t)
            self.assertEqual(survival(2, t, width=1), Fraction(n, 3**10))

    def test_uniform_and_mixed_lengths(self):
        for lengths in ((3, 3, 3), (3, 4, 5)):
            quiet = [survival(g, 400)/survival(g, 999) for g in lengths]
            probabilities = Counter()
            for flags in product((0, 1), repeat=len(lengths)):
                weight = 1
                for flag, p in zip(flags, quiet, strict=True):
                    weight *= 1-p if flag else p
                probabilities[sum(flags)] += weight
            tails = [lower_tail(lengths, k) for k in range(len(lengths)+1)]
            self.assertEqual([tails[0]]+[b-a for a, b in pairwise(tails)],
                             [probabilities[i] for i in range(4)])
            self.assertEqual(tails[-1], 1)
