"""A fixed synthetic noise check on timestamp arrays in microseconds.

The input proposal uses local row indices and a previously estimated offset.
No labels, clock prior on the offset, seed or noise flags enter this check.
"""
from fractions import Fraction
from itertools import combinations, pairwise

# Variance of the discrete uniform distribution on -200..200 microseconds.
VARIANCE = 200 * 201 // 3
LIMIT = 2 * VARIANCE


def start_rate(times):
    """Select the rate closest to 1 under bounded measurement error at starts."""
    if not times:
        return None
    low, high = Fraction(999, 1000), Fraction(1001, 1000)
    for (a, b), (c, d) in combinations(times, 2):
        x, y = c-a, d-b
        # |y-k*x| <= 6400*(1+k). Here x >= 0 but y can be negative.
        low = max(low, Fraction(y-6400, x+6400))
        if x > 6400:
            high = min(high, Fraction(y+6400, x-6400))
        elif x < 6400:
            low = max(low, Fraction(y+6400, x-6400))
        elif y < -6400:
            return None
        if low > high:
            return None
    return min(high, max(low, Fraction(1)))


def transitions(times):
    good = 0
    for (a, b), (c, d) in pairwise(times):
        x, y = c-a, d-b
        good += 1000 * abs(y-x) <= 40_000_000 + x
    return good, max(0, len(times)-1)


def measure(data, pairs):
    def starts(subset):
        return sorted((data["A"][i][0], data["B"][j][0]) for i, j in subset)

    times = starts(pairs)
    k = start_rate(times)
    selected = []
    total = count = 0
    if k is not None:
        m, n = k.numerator, k.denominator
        for pair in pairs:
            i, j = pair
            valid = True
            for (a, b), (c, d) in zip(pairwise(data["A"][i]), pairwise(data["B"][j]), strict=True):
                error = n*(d-c) - m*(b-a)
                # Accumulate every original interval, including rejected pairs.
                total += error**2
                count += 1
                valid &= abs(error) <= 200*(m+n)
            if valid:
                selected.append(pair)
    energy = Fraction(total, count*(m*m+n*n)) if count else None
    good, steps = transitions(times)
    kept, remaining = transitions(starts(selected))
    stats = dict(compatible=k is not None, rate_ppm=float((k-1)*1_000_000) if k else None,
                 energy=float(energy) if energy is not None else None,
                 energy_ok=energy is not None and energy <= LIMIT, intervals=count,
                 selected=len(selected), consistent=good, transitions=steps,
                 selected_consistent=kept, selected_transitions=remaining)
    return selected, stats


def decide(raw, measurements, local=False):
    """local=True omits only the set-wide energy check."""
    selected, stats = measurements
    if raw["offset_s"] is None:
        reason = "original_abstention"
    elif len(raw["pairs"]) < 5:
        reason = "too_few_pairs"
    elif 10*stats["consistent"] < 9*stats["transitions"]:
        reason = "inconsistent_starts"
    elif not stats["compatible"]:
        reason = "incompatible_starts"
    elif not local and not stats["energy_ok"]:
        reason = "excess_energy"
    elif len(selected) < 5:
        reason = "too_few_selected"
    elif 10*stats["selected_consistent"] < 9*stats["selected_transitions"]:
        reason = "inconsistent_selected_starts"
    else:
        reason = "kept" if len(selected) == len(raw["pairs"]) else "partial"
    keep = reason in ("kept", "partial")
    return dict(offset_s=raw["offset_s"] if keep else None,
                pairs=selected if keep else [], reason=reason, **stats)


def apply_gate(data, raw, local=False):
    return decide(raw, measure(data, raw["pairs"]), local=local)
