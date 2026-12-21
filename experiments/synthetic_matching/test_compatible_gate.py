"""Hand-built proposals for COMPATIBLE_PLAN.md."""
import sys
import unittest
from copy import deepcopy
from itertools import accumulate
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from compatible_gate import apply_gate
from length_gate import lower_tail


def fixture(rows, *, offset=7, shifts=None):
    data = {"A": [], "B": []}
    for i, errors in enumerate(rows):
        a = 10_000_000 + 4_000_000*i
        b = a + (offset or 0)*1_000_000 + (shifts[i] if shifts else 0)
        data["A"].append(list(accumulate([100_000]*len(errors), initial=a)))
        data["B"].append(list(accumulate([100_000+d for d in errors], initial=b)))
    data["B"].reverse()
    pairs = [[i, len(rows)-1-i] for i in reversed(range(len(rows)))]
    return data, dict(pairs=pairs, offset_s=offset)


class CompatibleGate(unittest.TestCase):
    def check(self, sample, candidates, *, accept=True, compatible=True):
        data, raw = sample
        before = deepcopy(sample)
        for local in (False, True):
            out = apply_gate(data, raw, local=local)
            self.assertEqual(sample, before)
            self.assertEqual(out["compatible"], compatible)
            if compatible:
                self.assertEqual(out["selected"], len(candidates))
                self.assertEqual(out["witnesses"], len(raw["pairs"])-len(candidates))
            keep = (compatible and (accept or local) and len(candidates) >= 5
                    and raw["offset_s"] is not None)
            expected = [p for p in raw["pairs"] if p[0] in candidates] if keep else []
            self.assertEqual(out["pairs"], expected)
            self.assertEqual(out["offset_s"], raw["offset_s"] if keep else None)

    def test_local_limit_is_inclusive_and_counts_rows_once(self):
        rows = [[400, -400, 0]*4]*5 + [[401, -401, 0], [0, -1000, 0, 0]]
        sample = fixture(rows, offset=-7)
        self.check(sample, range(5))
        # The two rejected rows still contribute their own lengths to the tail.
        expected = lower_tail((3, 4, 12, 12, 12, 12, 12), 2)
        self.assertEqual(apply_gate(*sample)["tail"], float(expected))

    def test_no_rounding_exception_and_length_changes_decision(self):
        for peak in (0, 2):
            short = fixture([[peak]*3]*5, offset=0)
            long = fixture([[peak]*23]*5, offset=0)
            self.check(short, range(5), accept=False)
            self.check(long, range(5))
            self.assertGreaterEqual(apply_gate(*short)["tail"], 0.01)
            self.assertLess(apply_gate(*long)["tail"], 0.01)

    def test_start_span_includes_nonadjacent_rows_even_if_excluded(self):
        rows = [[0]*23]*5 + [[401]*23]
        for extra in (0, 1):
            shifts = [-6400, 0, 0, 0, 0, 6400+extra]
            self.check(fixture(rows, shifts=shifts), range(5), compatible=extra == 0)

    def test_minimum_support_and_no_unilateral_clock_correction(self):
        self.check(fixture([]), [], compatible=False)
        self.check(fixture([[0]*23]*4), range(4))
        self.check(fixture([[0]*23]*4 + [[-401]*23]), range(4))
        self.check(fixture([[0]*23]*5, offset=None), range(5))
