"""Fixed small examples for LENGTH_PLAN.md."""
import sys
import unittest
from copy import deepcopy
from itertools import accumulate
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from length_gate import apply_gate


def fixture(errors, *, gaps=3, offset=7, step=0):
    data = {"A": [], "B": []}
    for i, error in enumerate(errors):
        a = 10_000_000 + 3_998_720*i
        b = a + (offset or 0)*1_000_000 + step*i
        data["A"].append(list(accumulate([100_000]*gaps, initial=a)))
        deltas = [100_000]*(gaps-1) + [100_000+error]
        data["B"].append(list(accumulate(deltas, initial=b)))
    data["B"].reverse()
    pairs = [[i, len(errors)-1-i] for i in reversed(range(len(errors)))]
    return data, dict(pairs=pairs, offset_s=offset)


class LengthGate(unittest.TestCase):
    def check(self, sample, own, *, transfer=False, rounding=False):
        data, raw = sample
        before = deepcopy(sample)
        for local in (False, True):
            result = apply_gate(data, raw, local=local)
            self.assertEqual(before, sample)
            self.assertEqual(result["witnesses"], len(own))
            self.assertEqual(result["rounding"], rounding)
            extend = transfer and not local
            self.assertEqual(result["transfer"], extend)
            eligible = [p for p in raw["pairs"] if p[0] in own or rounding or extend]
            accepted = len(eligible) >= 5 and raw["offset_s"] is not None
            self.assertEqual(result["pairs"], eligible if accepted else [])
            self.assertEqual(result["offset_s"], raw["offset_s"] if accepted else None)

    def test_strict_witness_threshold_and_minimum_count(self):
        for n in (4, 5):
            sample = fixture([-401]*n + [400, -400], offset=0)
            self.check(sample, range(n), transfer=n == 5)

    def test_rounding_is_global_and_requires_original_support(self):
        for peak in (2, 3):
            self.check(fixture([2]*4 + [-peak]), [], rounding=peak == 2)
        self.check(fixture([0]*4), [], rounding=True)
        self.check(fixture([0]*5, offset=None), [], rounding=True)

    def test_same_witness_count_in_short_and_long_series(self):
        errors = [401]*5 + [0]*7
        short, long = (fixture(errors, gaps=g) for g in (3, 23))
        self.check(short, range(5), transfer=True)
        self.check(long, range(5))
        self.assertGreaterEqual(apply_gate(*short)["tail"], 0.01)
        self.assertLess(apply_gate(*long)["tail"], 0.01)

    def test_integer_acceptance_limit_for_transfer(self):
        for peak in (999, 1000):
            sample = fixture([401]*4 + [-peak, 0], offset=-7)
            self.check(sample, range(5), transfer=peak == 999)

    def test_nonunit_rate_and_incompatible_starts(self):
        # With six rows the endpoints force k=1.001. The final gap errors
        # become 401 and 400 respectively, with a witness threshold of 400.2.
        sample = fixture([501]*5 + [500], step=6560)
        self.check(sample, range(5))
        data, raw = sample
        data["B"][0] = [t + 1 for t in data["B"][0]]
        for local in (False, True):
            answer = apply_gate(data, raw, local=local)
            self.assertEqual(answer["pairs"], [])
            self.assertIsNone(answer["offset_s"])
