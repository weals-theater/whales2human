"""Paired synthetic prefixes and post-prediction metrics for the length test."""
from itertools import accumulate, pairwise
from random import Random

from length_gate import survival

SEEDS = tuple(range(13001, 13065))
LENGTHS = (4, 6, 12, 24, 48, 96)
OFFSET = 7_000_000
DELAY = 1000


def history(seed, length):
    """Generate a prefix and its separate event and noise ledger."""
    if length not in LENGTHS:
        raise ValueError("Unexpected number of clicks")
    positions = list(range(24))
    Random(f"{seed}/length/roles").shuffle(positions)
    shared = set(positions[:12])
    templates = []
    for i in range(24):
        rhythm = Random(f"{seed}/length/rhythm/{i}")
        gaps = [80_000+3000*i] + [rhythm.randint(80_000, 160_000) for _ in range(length-2)]
        templates.append(list(accumulate(gaps, initial=10_000_000+20_000_000*i)))

    data, events, physical, starts, intervals, clicks = {}, {}, {}, {}, {}, {}
    for side, clock in (("A", 0), ("B", OFFSET)):
        order = list(range(24))
        Random(f"{seed}/length/order/{side}").shuffle(order)
        onset = Random(f"{seed}/length/start/{side}")
        for table in data, events, physical, starts, intervals, clicks:
            table[side] = []
        for i in order:
            gap = Random(f"{seed}/length/gap/{side}/{i}")
            mark = Random(f"{seed}/length/mark/{side}/{i}")
            start = onset.randint(-3000, 3000)
            lag = DELAY if side == "B" and i not in shared else 0
            series = [t+lag for t in templates[i]]
            errors = [gap.randint(-200, 200) for _ in range(length-1)]
            jitter = [mark.randint(-200, 200) if i in shared else 0 for _ in series]
            drift = accumulate(errors, initial=start)
            data[side].append([clock+t+u+e for t, u, e in zip(series, drift, jitter, strict=True)])
            events[side].append(f"{'shared' if i in shared else side}-{i}")
            physical[side].append(series)
            starts[side].append(start)
            intervals[side].append(errors)
            clicks[side].append(jitter)
    lookup = {e: j for j, e in enumerate(events["B"])}
    pairs = [[i, lookup[e]] for i, e in enumerate(events["A"]) if e in lookup]
    return data, dict(pairs=pairs, events=events, physical_us=physical, start_errors_us=starts,
                      gap_errors_us=intervals, click_errors_us=clicks, ppm=0, shift_us=OFFSET,
                      delay_us=DELAY)


def check_proposals(data, truth, raw):
    """Count integer boundary cases separately from the float matcher."""
    proposed = set(map(tuple, raw["pairs"]))
    ranks = [sorted(range(24), key=data[s].__getitem__) for s in ("A", "B")]
    eligible = set(zip(*ranks, strict=True))
    gold = set(map(tuple, truth["pairs"]))
    if not proposed <= eligible or not eligible-gold <= proposed or raw["offset_s"] != 7:
        raise ValueError("Unexpected assignment, missing gap-only position or wrong offset")
    flags = dict(passed999=0, passed1000=0, boundary=0, direct999=0, raw_direct=0)
    for i, j in gold:
        a, b = data["A"][i], data["B"][j]
        peak = max(abs((v-u)-(y-x)) for (x, y), (u, v) in
                   zip(pairwise(a), pairwise(b), strict=True))
        kept = (i, j) in proposed
        if (peak <= 999 and not kept) or (peak > 1000 and kept):
            raise ValueError("Float matcher outside integer bounds")
        flags["passed999"] += peak <= 999
        flags["passed1000"] += peak <= 1000
        flags["boundary"] += peak == 1000
        flags["direct999"] += 400 < peak <= 999
        flags["raw_direct"] += peak > 400 and kept
    return flags


def theory(length):
    g = length-1
    quiet, strict, inclusive = (survival(g, t) for t in (400, 999, 1000))
    return dict(s400=float(quiet), s999=float(strict), s1000=float(inclusive),
                direct_probability=float(strict-quiet), conditional=float(1-quiet/strict))
