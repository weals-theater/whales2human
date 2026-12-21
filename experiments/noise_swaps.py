"""Check identifiability when only nonshared events have extra click noise.

All times are integer microseconds. The feasibility calculation is separate
from the blind filters and can use the true clock, delay and overlap count.
"""
from itertools import accumulate, pairwise
from math import comb
from random import Random

SEEDS = tuple(range(12001, 12065))
DELAYS = (1000, 3000, 6001)
OFFSET = 7_000_000
SHARED = 12


def history(seed, delay):
    if delay not in DELAYS:
        raise ValueError("Unexpected delay")
    positions = list(range(24))
    Random(f"{seed}/swap/roles").shuffle(positions)
    shared = set(positions[:SHARED])
    program = Random(f"{seed}/swap/program")
    templates = []
    for i in range(24):
        gaps = [80_000 + 3000*i] + [program.randint(80_000, 160_000) for _ in range(4)]
        templates.append(list(accumulate(gaps, initial=10_000_000 + 4_000_000*i)))

    data, physical, events, starts, gaps, clicks = {}, {}, {}, {}, {}, {}
    for side, clock in (("A", 0), ("B", OFFSET)):
        order = list(range(24))
        Random(f"{seed}/swap/order/{side}").shuffle(order)
        onset = Random(f"{seed}/swap/start/{side}")
        interval = Random(f"{seed}/swap/gap/{side}")
        mark = Random(f"{seed}/swap/click/{side}")
        for table in data, physical, events, starts, gaps, clicks:
            table[side] = []
        for i in order:
            lag = delay if side == "B" and i not in shared else 0
            times = [t+lag for t in templates[i]]
            start = onset.randint(-3000, 3000)
            errors = [interval.randint(-200, 200) for _ in range(5)]
            jitter = [0 if i in shared else mark.randint(-200, 200) for _ in times]
            drift = accumulate(errors, initial=start)
            data[side].append([clock+t+u+e for t, u, e in zip(times, drift, jitter, strict=True)])
            physical[side].append(times)
            events[side].append(f"{'shared' if i in shared else side}-{i}")
            starts[side].append(start)
            gaps[side].append(errors)
            clicks[side].append(jitter)

    index = {e: j for j, e in enumerate(events["B"])}
    pairs = [[i, index[e]] for i, e in enumerate(events["A"]) if e in index]
    return data, dict(events=events, pairs=pairs, physical_us=physical,
                      start_errors_us=starts, gap_errors_us=gaps, click_errors_us=clicks,
                      shift_us=OFFSET, ppm=0, delay_us=delay)


def witness(a, b, lag):
    """Construct a common program and bounded errors, or prove infeasibility.

    A zero lag requires gap noise only. A positive lag also allows mark noise.
    The latent state is cumulative error on B minus cumulative error on A,
    before mark noise. All steps and all reachable intervals are integral.
    """
    width = 400 if lag else 0
    z = [y-x-OFFSET-lag for x, y in zip(a, b, strict=True)]
    reachable = []
    lo, hi = -6000, 6000
    for value in z:
        lo, hi = max(lo, value-width), min(hi, value+width)
        if lo > hi:
            return None
        reachable.append((lo, hi))
        lo, hi = lo-400, hi+400

    path = []
    state = 0
    for lo, hi in reversed(reachable):
        state = min(hi, max(lo, state))
        path.append(state)
    path.reverse()

    # Split each B-A difference into two signed errors within the individual bound.
    def split(deltas, limit):
        left = [-(d//2) for d in deltas]
        right = [u+d for u, d in zip(left, deltas, strict=True)]
        if max(map(abs, left+right)) > limit:
            raise ValueError("Invalid error reconstruction")
        return left, right

    starts = split([path[0]], 3000)
    gaps = split([y-x for x, y in pairwise(path)], 200)
    marks = split([u-x for u, x in zip(z, path, strict=True)], width//2)
    programs = []
    for side, row, shift in ((0, a, 0), (1, b, OFFSET+lag)):
        drift = accumulate(gaps[side], initial=starts[side][0])
        programs.append([t-shift-u-e for t, u, e in zip(row, drift, marks[side], strict=True)])
    if programs[0] != programs[1] or any(x >= y for x, y in pairwise(programs[0])):
        raise ValueError("Witness does not reproduce both rows with a positive-gap program")
    return dict(program_us=programs[0], lag_us=lag, starts_us=[s[0] for s in starts],
                gaps_us=gaps, marks_us=marks)


def feasible(data, delay):
    """Known chronological correspondence and overlap size. No event identities."""
    ranks = [sorted(range(len(rows)), key=rows.__getitem__) for rows in (data["A"], data["B"])]
    must, either = set(), set()
    for i, j in zip(*ranks, strict=True):
        a, b = data["A"][i], data["B"][j]
        common = witness(a, b, 0) is not None
        separate = witness(a, b, delay) is not None
        if not (common or separate):
            raise ValueError("Both hypotheses impossible")
        if common:
            (either if separate else must).add((i, j))
    need = SHARED-len(must)
    if not 0 <= need <= len(either):
        raise ValueError("Overlap count impossible")
    # A locally ambiguous position can still be forced by the global count.
    forced = must | either if need == len(either) else must
    possible = must | either if need else must
    return forced, possible, comb(len(either), need)


def evaluate(data, truth):
    forced, possible, ways = feasible(data, truth["delay_us"])
    actual = set(map(tuple, truth["pairs"]))
    if len(actual) != SHARED or not forced <= actual <= possible:
        raise ValueError("True ledger outside feasible family")
    return dict(ledgers=ways, forced=len(forced), unavoidable_fp=len(possible-actual))
