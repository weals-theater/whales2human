"""Boundary cases for integer feasibility and the fixed overlap constraint."""
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from noise_swaps import OFFSET, feasible, witness


def rows(residuals, lag):
    a = [100_000*i for i in range(len(residuals))]
    return a, [x+OFFSET+lag+e for x, e in zip(a, residuals, strict=True)]


class NoiseSwaps(unittest.TestCase):
    def test_shared_limits(self):
        self.assertIsNotNone(witness(*rows([-6000, -6400, -6000, -5601], 0), 0))
        self.assertIsNone(witness(*rows([-6001, -6000], 0), 0))
        self.assertIsNone(witness(*rows([6000, 6401], 0), 0))

    def test_mixed_global_limits(self):
        # Each step alone is admissible, yet the two-step difference cannot exceed 1600.
        for sign in (1, -1):
            z = [sign*x for x in (0, 801, 1600)]
            self.assertIsNotNone(witness(*rows(z, 1000), 1000))
            z[-1] += sign
            self.assertIsNone(witness(*rows(z, 1000), 1000))
        self.assertIsNotNone(witness(*rows([6400, 6800], 1000), 1000))
        self.assertIsNone(witness(*rows([6400, 6801], 1000), 1000))

    def test_count_can_force_locally_ambiguous_positions(self):
        for n, required, potential, ways in ((12, 12, 12, 1), (13, 0, 13, 13)):
            data = dict(A=[], B=[])
            for i in range(24):
                for side, row in zip(("A", "B"), rows([0, 0, 0, 0], 0 if i < n else 7000)):
                    data[side].append([x+4_000_000*i for x in row])
            must, possible, count = feasible(data, 1000)
            self.assertEqual((len(must), len(possible), count), (required, potential, ways))
