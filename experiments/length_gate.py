"""Use the series length to check for extra click noise. Times in integer µs."""
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate, pairwise
from math import comb

from interval_energy import start_rate, transitions


def window(values, radius, output_radius):
    """Centered sum for each requested output index, with zero padding."""
    offset = len(values)//2
    sums = list(accumulate(values, initial=0))
    return [sums[min(len(values), i+radius+1)] - sums[max(0, i-radius)]
            for i in range(offset-output_radius, offset+output_radius+1)]


class Paths:
    """Count paths whose successive residuals never exceed the absolute limit."""
    def __init__(self, limit, width):
        self.limit = limit
        self.width = width
        self.triangle = [2*width+1-abs(i) for i in range(-2*width, 2*width+1)]
        self.state = self.triangle
        self.totals = [sum(self.state)]

    def count(self, gaps):
        while len(self.totals) <= gaps:
            # The gap difference is a sum of two symmetric uniforms.
            # Convolve twice, then sum over previous states within the limit.
            w = self.width
            once = window(self.state, w, 3*w)
            twice = window(once, w, 4*w)
            compatible = window(twice, self.limit, 2*w)
            self.state = [a*b for a, b in zip(self.triangle, compatible, strict=True)]
            self.totals.append(sum(self.state))
        return self.totals[gaps]


@lru_cache(maxsize=16)
def paths(limit, width):
    return Paths(limit, width)


def survival(gaps, limit, width=200):
    """Exact probability under independent integer errors on gaps and clicks."""
    if min(gaps, limit, width) < 0:
        raise ValueError("Negative gap count, bound or noise width")
    return Fraction(paths(limit, width).count(gaps), (2*width+1)**(4*gaps+2))


@lru_cache(maxsize=256)
def lower_tail(lengths, observed):
    """Inclusive lower tail, given the original strict integer tolerance.

    lengths lists gap counts. Identical counts use the binomial shortcut.
    All arithmetic through the decision boundary is integral or rational.
    """
    if observed == len(lengths):
        return Fraction(1)
    if len(set(lengths)) == 1:
        n = len(lengths)
        total = paths(999, 200).count(lengths[0])
        quiet = paths(400, 200).count(lengths[0])
        return Fraction(sum(comb(n, i)*(total-quiet)**i * quiet**(n-i)
                            for i in range(observed+1)), total**n)

    counts = [1] + [0]*observed
    denominator = 1
    for gaps in lengths:
        total = paths(999, 200).count(gaps)
        quiet = paths(400, 200).count(gaps)
        for i in range(observed, 0, -1):
            counts[i] = counts[i]*quiet + counts[i-1]*(total-quiet)
        counts[0] *= quiet
        denominator *= total
    return Fraction(sum(counts), denominator)


def measure(data, pairs):
    times = sorted((data["A"][i][0], data["B"][j][0]) for i, j in pairs)
    good, steps = transitions(times)
    rate = start_rate(times)
    direct, lengths = [], []
    rounding = transfer = False
    tail = None
    if rate is not None:
        m, n = rate.numerator, rate.denominator
        peak = 0
        for pair in pairs:
            i, j = pair
            a, b = data["A"][i], data["B"][j]
            worst = max(abs(n*(v-u)-m*(y-x)) for (x, y), (u, v) in
                        zip(pairwise(a), pairwise(b), strict=True))
            peak = max(peak, worst)
            lengths.append(len(a)-1)
            if worst > 200*(m+n):
                direct.append(pair)
        rounding = peak <= 2*n
        if len(direct) >= 5 and rate == 1 and peak <= 999:
            tail = lower_tail(tuple(sorted(lengths)), len(direct))
            transfer = 100*tail >= 1
    stats = dict(compatible=rate is not None, rate_ppm=float((rate-1)*1_000_000) if rate else None,
                 consistent=good, transitions=steps, witnesses=len(direct), rounding=rounding,
                 tail=float(tail) if tail is not None else None)
    return direct, transfer, stats


def decide(data, raw, measurements, local=False):
    direct, allowed, stats = measurements
    transfer = allowed and not local
    chosen = raw["pairs"] if transfer or stats["rounding"] else direct
    times = sorted((data["A"][i][0], data["B"][j][0]) for i, j in chosen)
    good, steps = transitions(times)
    if raw["offset_s"] is None:
        reason = "original_abstention"
    elif len(raw["pairs"]) < 5:
        reason = "too_few_pairs"
    elif 10*stats["consistent"] < 9*stats["transitions"]:
        reason = "inconsistent_starts"
    elif not stats["compatible"]:
        reason = "incompatible_starts"
    elif len(chosen) < 5:
        reason = "too_few_witnesses"
    elif 10*good < 9*steps:
        reason = "inconsistent_selected_starts"
    elif stats["rounding"]:
        reason = "rounding"
    else:
        reason = "kept" if len(chosen) == len(raw["pairs"]) else "partial"
    keep = reason in ("rounding", "kept", "partial")
    return dict(offset_s=raw["offset_s"] if keep else None, pairs=chosen if keep else [],
                reason=reason, transfer=transfer and keep, selected=len(chosen),
                selected_consistent=good, selected_transitions=steps, **stats)


def apply_gate(data, raw, local=False):
    return decide(data, raw, measure(data, raw["pairs"]), local)
