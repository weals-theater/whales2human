"""Hand-computed proposals for ODDS_PLAN.md."""
import sys
import unittest
from copy import deepcopy
from itertools import accumulate
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from odds_gate import apply_gate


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


class OddsGate(unittest.TestCase):
    def check(self, sample, own, quiet=(), *, compatible=True, transfer=False):
        data, raw = sample
        before = deepcopy(sample)
        for local in (False, True):
            result = apply_gate(data, raw, local=local)
            self.assertEqual(sample, before)
            self.assertEqual(result["compatible"], compatible)
            self.assertEqual(result["eligible"], len(own)+len(quiet))
            self.assertEqual(result["witnesses"], len(own))
            extend = transfer and not local
            self.assertEqual(result["transfer"], extend)
            chosen = set(own) | (set(quiet) if extend else set())
            keep = compatible and len(own) >= 5 and raw["offset_s"] is not None
            expected = [p for p in raw["pairs"] if p[0] in chosen] if keep else []
            self.assertEqual(result["pairs"], expected)
            self.assertEqual(result["offset_s"], raw["offset_s"] if keep else None)

    def test_signed_peaks_and_integer_cutoff(self):
        rows = [[401, 0, -999]]*5 + [[400, -400, 0], [401, -1000, 0]]
        sample = fixture(rows, offset=-7)
        self.check(sample, range(5), [5], transfer=True)
        # The entire final row is absent from both the decision and the odds.
        self.assertEqual(apply_gate(*sample)["ratio"], apply_gate(*fixture(rows[:-1]))["ratio"])

    def test_five_distinct_witnesses_required_even_with_favorable_odds(self):
        for n in (4, 5):
            sample = fixture([[-401]*3]*n + [[1000]*3], offset=0)
            self.check(sample, range(n), transfer=n == 5)
            self.assertEqual(apply_gate(*sample)["ratio"], 2**n)
        self.check(fixture([[2, -2, 0]]*6), [], range(6))

    def test_which_rows_are_long_changes_the_odds(self):
        # Identical lengths and witness counts, with the two long rows
        # contributing evidence against transfer only if they are quiet.
        long_quiet = fixture([[401]*3]*5 + [[0]*23]*2)
        long_loud = fixture([[401]*23]*2 + [[401]*3]*3 + [[0]*3]*2)
        self.check(long_quiet, range(5), [5, 6])
        self.check(long_loud, range(5), [5, 6], transfer=True)
        self.assertLess(apply_gate(*long_quiet)["ratio"], 1)
        self.assertGreater(apply_gate(*long_loud)["ratio"], 1)

    def test_start_span_includes_ineligible_rows(self):
        for extra in (0, 1):
            sample = fixture([[401]*3]*5 + [[1000]*3],
                             shifts=[-6400, 0, 0, 0, 0, 6400+extra])
            self.check(sample, range(5), compatible=extra == 0, transfer=extra == 0)
        self.check(fixture([[401]*3]*5, offset=None), range(5))

    def test_no_eligible_rows(self):
        for rows in ([], [[-1000]*3]*5):
            sample = fixture(rows)
            self.check(sample, [], compatible=bool(rows))
            self.assertIsNone(apply_gate(*sample)["ratio"])
