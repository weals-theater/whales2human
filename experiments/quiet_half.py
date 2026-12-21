"""Timestamp-only post-filter for a proposed alignment. Times in integer µs."""
from fractions import Fraction
from itertools import pairwise

from interval_energy import VARIANCE, decide, start_rate, transitions


def measure(data, pairs):
    def starts(subset):
        return sorted((data["A"][i][0], data["B"][j][0]) for i, j in subset)

    times = starts(pairs)
    rate = start_rate(times)
    selected, scores = [], []
    if rate is not None:
        m, n = rate.numerator, rate.denominator
        for pair in pairs:
            i, j = pair
            errors = [n*(d-c) - m*(b-a) for (a, b), (c, d) in
                      zip(pairwise(data["A"][i]), pairwise(data["B"][j]), strict=True)]
            # Every proposed series contributes one score, even if later excluded.
            scores.append(Fraction(sum(x*x for x in errors), len(errors)*(m*m+n*n)))
            if max(map(abs, errors)) <= 200*(m+n):
                selected.append(pair)

    size = (len(scores)+1)//2
    mean = sum(sorted(scores)[:size])/size if size else None
    good, steps = transitions(times)
    kept, remaining = transitions(starts(selected))
    stats = dict(compatible=rate is not None, rate_ppm=float((rate-1)*1_000_000) if rate else None,
                 half_size=size, half_energy=float(mean) if mean is not None else None,
                 energy_ok=mean is not None and mean <= VARIANCE, selected=len(selected),
                 consistent=good, transitions=steps,
                 selected_consistent=kept, selected_transitions=remaining)
    return selected, stats


def apply_gate(data, raw, local=False):
    """Use the existing decision checks. local=True skips only the half-mean veto."""
    return decide(raw, measure(data, raw["pairs"]), local=local)
