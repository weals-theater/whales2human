"""Hand-computed examples for QUIET_HALF_PLAN.md."""
import sys
import unittest
from copy import deepcopy
from itertools import accumulate
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from quiet_half import apply_gate


def fixture(rows, offset):
    data = {"A": [], "B": []}
    for i, errors in enumerate(rows):
        start = 10_000_000 + 4_000_000 * i
        other = start + (offset or 0) * 1_000_000
        data["A"].append(list(accumulate([100_000] * len(errors), initial=start)))
        data["B"].append(list(accumulate([100_000 + e for e in errors], initial=other)))
    data["B"].reverse()
    pairs = [[i, len(rows)-1-i] for i in reversed(range(len(rows)))]
    return data, dict(pairs=pairs, offset_s=offset)


class QuietHalf(unittest.TestCase):
    def check(self, rows, energy, eligible, offset=7):
        data, raw = fixture(rows, offset)
        before = deepcopy((data, raw))
        for local in (False, True):
            out = apply_gate(data, raw, local=local)
            self.assertEqual((data, raw), before)
            self.assertEqual(out["half_size"], (len(rows)+1)//2)
            self.assertAlmostEqual(out["half_energy"], energy)
            self.assertEqual(out["energy_ok"], energy <= 13_400)
            accepted = offset is not None and len(eligible) >= 5 and (local or energy <= 13_400)
            expected = [p for p in raw["pairs"] if p[0] in eligible] if accepted else []
            self.assertEqual(out["pairs"], expected)
            self.assertEqual(out["offset_s"], offset if accepted else None)

    def test_exact_boundary_and_odd_count(self):
        # With k=1, the three lowest energies are d²/2, 20,000 and 20,000.
        # d=20 lands exactly on 13,400. Rounding n/2 down would also admit 21.
        for d in (20, 21):
            rows = [[e]*3 for e in (400, 200, d, 400, 200)]
            self.check(rows, (d*d + 80_000)/6, range(5), offset=0)

    def test_equal_weight_per_series_and_return_beyond_quiet_half(self):
        # Pooling the 13 intervals would yield 16,827 instead of 10,417.
        rows = [[0]*3, [250]*7, [0]*3] + [[-400]*3]*3
        self.check(rows, 31_250/3, range(6), offset=-7)

    def test_half_is_taken_before_local_exclusions(self):
        # Four of seven include two rows at 31,250. Three of five would pass.
        rows = [[0]*3]*2 + [[250]*3]*3 + [[-401]*3]*2
        self.check(rows, 15_625, range(5))

    def test_one_bad_gap_excludes_a_pair_and_can_cancel_the_offset(self):
        for n in (4, 5):
            self.check([[0]*3]*n + [[0, -401, 0]], 0, range(n))
        self.check([[0]*3]*5, 0, range(5), offset=None)
