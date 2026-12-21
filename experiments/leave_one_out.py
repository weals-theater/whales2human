"""Test for additional click jitter using other proposed series.

Each series contributes neighboring differences only within its own row.
The common rate is fixed once from starts, before leaving any row out.
"""
from itertools import pairwise

from interval_energy import VARIANCE, start_rate, transitions

LIMIT = 5 * VARIANCE  # midpoint of 2 and 8 times the single-error variance


def measure(data, pairs):
    times = sorted((data["A"][i][0], data["B"][j][0]) for i, j in pairs)
    rate = start_rate(times)
    consistent, steps = transitions(times)
    stats = dict(compatible=rate is not None, rounding=False, own=0, transferred=0,
                 rate_ppm=None, consistent=consistent, transitions=steps)
    if rate is None:
        return [], [], stats

    m, n = rate.numerator, rate.denominator
    stats["rate_ppm"] = float((rate-1)*1_000_000)
    rows = []
    total = count = peak = 0
    for i, j in pairs:
        a, b = data["A"][i], data["B"][j]
        errors = [n*(v-u) - m*(t-s)
                  for (s, t), (u, v) in zip(pairwise(a), pairwise(b), strict=True)]
        largest = max(map(abs, errors))
        peak = max(peak, largest)
        value = sum((y-x)**2 for x, y in pairwise(errors))
        size = len(errors) - 1
        rows.append((largest > 200*(m+n), value, size))
        total += value
        count += size

    own, extended = [], []
    for pair, (direct, value, size) in zip(pairs, rows, strict=True):
        if direct:
            own.append(pair)
            extended.append(pair)
        elif (len(pairs) >= 6 and count > size and
              total - value >= LIMIT * (m*m+n*n) * (count-size)):
            extended.append(pair)
    stats.update(own=len(own), transferred=len(extended)-len(own), rounding=peak <= 2*n)
    return own, extended, stats


def decide(data, raw, measurements, local=False):
    own, extended, stats = measurements
    chosen = own if local else extended
    if stats["rounding"]:
        chosen = raw["pairs"]
    good, steps = transitions(sorted((data["A"][i][0], data["B"][j][0]) for i, j in chosen))
    if raw["offset_s"] is None:
        reason = "original_abstention"
    elif len(raw["pairs"]) < 5:
        reason = "too_few_pairs"
    elif 10*stats["consistent"] < 9*stats["transitions"]:
        reason = "inconsistent_starts"
    elif not stats["compatible"]:
        reason = "incompatible_starts"
    elif len(chosen) < 5:
        reason = "too_few_selected"
    elif 10*good < 9*steps:
        reason = "inconsistent_selected_starts"
    elif stats["rounding"]:
        reason = "rounding"
    else:
        reason = "kept" if len(chosen) == len(raw["pairs"]) else "partial"
    keep = reason in ("kept", "partial", "rounding")
    return dict(offset_s=raw["offset_s"] if keep else None, pairs=chosen if keep else [],
                selected=len(chosen), selected_consistent=good, selected_transitions=steps,
                reason=reason, **stats)


def apply_gate(data, raw, local=False):
    return decide(data, raw, measure(data, raw["pairs"]), local)
