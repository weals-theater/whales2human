"""Paired synthetic histories with extra mark noise confined to shared series."""
from fractions import Fraction
from functools import lru_cache

from compatible_gate import peak
from length_gate import Paths, paths, survival
from paired_marks import (CROSS, DELAY, LENGTHS, PERCENTS, chance,
                          history as original_history)

SEEDS = tuple(range(15001, 15065))
MIRRORS = {case.replace("cross_", "mirror_"): args for case, args in CROSS.items()}


def history(seed, percent, length):
    """Keep the program and errors. Move the physical lag and update both ledgers."""
    data, truth = original_history(seed, percent, length)
    old = set(map(tuple, truth["pairs"]))
    ranks = [sorted(range(24), key=data[s].__getitem__) for s in ("A", "B")]
    shared = []
    for pos, (i, j) in enumerate(zip(*ranks, strict=True)):
        common = (i, j) not in old
        change = -DELAY if common else DELAY
        for table in (data, truth["physical_us"]):
            table["B"][j] = [x+change for x in table["B"][j]]
        for side, index in (("A", i), ("B", j)):
            truth["events"][side][index] = f"{'shared' if common else side}-{pos}"
        if common:
            shared.append([i, j])
    truth["pairs"] = sorted(shared)
    return data, truth


@lru_cache(maxsize=4)
def half_paths(limit, width):
    # Extra equally weighted component at zero for the mark difference.
    # Interval errors remain independent on both devices.
    process = Paths(limit, width)
    process.triangle[2*width] += (2*width+1)**2
    process.state = process.triangle
    process.totals[0] = sum(process.state)
    return process


@lru_cache(maxsize=2048)
def probability(gaps, percent, limit, width=200):
    """Probability that the largest absolute residual is <= limit."""
    if percent not in PERCENTS or min(limit, gaps, width) < 0:
        raise ValueError("Invalid noise parameters")
    if limit == 2*width:
        return chance(gaps, percent, width)
    if percent == 0:
        return survival(gaps, limit, width)
    if percent == 100:
        # The shared mark error cancels exactly.
        mass = sum(2*width+1-abs(x) for x in range(-2*width, 2*width+1) if abs(x) <= limit)
        return Fraction(mass, (2*width+1)**2)**gaps
    total = (2*width+1)**(4*gaps+2) * 2**(gaps+1)
    return Fraction(half_paths(limit, width).count(gaps), total)


def extends_on_all_direct(gaps):
    """12 direct plus 12 quiet rows of equal length. Test L > 1 exactly."""
    # L = (4*S400/(S400+S999))**12 under the filter's independent reference.
    return 3*paths(400, 200).count(gaps) > paths(999, 200).count(gaps)


def direct_chance(gaps, percent):
    return probability(gaps, percent, 999) - probability(gaps, percent, 400)


def theory(percent, clicks):
    g = clicks-1
    d = direct_chance(g, percent)
    transfer = extends_on_all_direct(g)
    return dict(direct_probability=float(d), local_perfect_probability=float(d**12),
                transfer_if_all_direct=transfer, perfect_probability=0.0 if transfer else float(d**12))


@lru_cache(maxsize=3)
def best(percent):
    """Exact finite search and a separate upper bound for all longer series."""
    # Maximizing D is equivalent to maximizing D**12. On a tie keep the shorter row.
    def objective(g):
        return Fraction(0) if extends_on_all_direct(g) else direct_chance(g, percent)

    g = max(range(3, 200), key=objective)
    value = objective(g)**12
    upper = probability(199, percent, 999)**12
    return dict(percent=percent, clicks=g+1, perfect=float(value), upper_after_200=float(upper),
                reaches_99=value*100 >= 99, global_bound=upper <= value)


def verify(data, truth, predictions):
    """Check the assumptions behind D**12 only after the blind prediction."""
    ranks = [sorted(range(24), key=data[s].__getitem__) for s in ("A", "B")]
    aligned = set(zip(*ranks, strict=True))
    peaks = {(i, j): peak(data["A"][i], data["B"][j]) for i, j in aligned}
    gold = set(map(tuple, truth["pairs"]))
    proposed = set(map(tuple, predictions["raw"]["pairs"]))
    new = set(map(tuple, predictions["new"]["pairs"]))
    local = set(map(tuple, predictions["local"]["pairs"]))
    eligible = {p for p, r in peaks.items() if r <= 999}
    direct = {p for p, r in peaks.items() if 400 < r <= 999}
    if not (len(gold) == 12 and direct <= gold <= aligned and eligible <= proposed <= aligned
            and all(peaks[p] <= 1000 for p in proposed) and predictions["raw"]["offset_s"] == 7
            and predictions["new"]["compatible"]):
        raise ValueError("Unexpected alignment, start span or tolerance")
    if local != (direct if len(direct) >= 5 else set()):
        raise ValueError("Unexpected local decision")
    extend = extends_on_all_direct(len(data["A"][0])-1)
    if (new == gold) != (direct == gold and not extend):
        raise ValueError("Unexpected exact recovery")
    if predictions["new"]["transfer"] and new-gold != aligned-gold:
        raise ValueError("Transfer must include all different positions")
    return dict(quiet_true=sum(peaks[p] <= 400 for p in gold), direct_true=len(direct),
                boundary=sum(peaks[p] == 1000 for p in gold),
                above=sum(peaks[p] > 1000 for p in gold))
