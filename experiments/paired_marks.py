"""Synthetic mixtures with controlled dependence between the recorders."""
from fractions import Fraction
from functools import lru_cache
from itertools import accumulate
from random import Random

from compatible_gate import peak
from length_gate import Paths, lower_tail, survival

SEEDS = tuple(range(14001, 14065))
LENGTHS = (6, 12, 24, 48, 96)
PERCENTS = (0, 50, 100)
CROSS = {f"cross_{p}_{n}": (p, n) for p in PERCENTS for n in LENGTHS}
OFFSET = 7_000_000
DELAY = 400


def history(seed, percent, length):
    """Generate a prefix and its separate event and noise ledger."""
    if percent not in PERCENTS or length not in LENGTHS:
        raise ValueError("Unexpected dependence or length")
    positions = list(range(24))
    Random(f"{seed}/paired/roles").shuffle(positions)
    shared = set(positions[:12])
    templates = []
    for i in range(24):
        rhythm = Random(f"{seed}/paired/rhythm/{i}")
        gaps = [80_000+3000*i] + [rhythm.randint(80_000, 160_000) for _ in range(length-2)]
        templates.append(list(accumulate(gaps, initial=10_000_000+20_000_000*i)))

    data, events, physical, starts, intervals, clicks = {}, {}, {}, {}, {}, {}
    for side, clock in (("A", 0), ("B", OFFSET)):
        order = list(range(24))
        Random(f"{seed}/paired/order/{side}").shuffle(order)
        onset = Random(f"{seed}/paired/start/{side}")
        for table in data, events, physical, starts, intervals, clicks:
            table[side] = []
        for i in order:
            gap = Random(f"{seed}/paired/gap/{side}/{i}")
            mark_a = Random(f"{seed}/paired/mark/A/{i}")
            mark_b = Random(f"{seed}/paired/mark/B/{i}")
            coin = Random(f"{seed}/paired/coin/{i}")
            start = onset.randint(-3000, 3000)
            lag = DELAY if side == "B" and i not in shared else 0
            series = [t+lag for t in templates[i]]
            errors = [gap.randint(-200, 200) for _ in range(length-1)]
            jitter = [0]*length
            if i not in shared:
                # Consume the same streams even when the errors are copied.
                for j in range(length):
                    a, b = mark_a.randint(-200, 200), mark_b.randint(-200, 200)
                    common = 50*coin.randrange(2) < percent
                    jitter[j] = a if side == "A" or common else b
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
                      delay_us=DELAY, percent=percent)


@lru_cache(maxsize=4)
def half_shared_paths(width):
    # With probability 1/2 the mark difference vanishes. Only the mark
    # distribution changes. The two gap errors remain independent uniforms.
    paths = Paths(2*width, width)
    paths.triangle[2*width] += (2*width+1)**2
    paths.state = paths.triangle
    paths.totals[0] = sum(paths.triangle)
    return paths


@lru_cache(maxsize=1024)
def chance(gaps, percent, width=200):
    """P(all absolute residuals <= 2*width) on a different-event row."""
    if percent not in PERCENTS or min(gaps, width) < 0:
        raise ValueError("Invalid noise model")
    if percent == 0:
        return survival(gaps, 2*width, width)
    if percent == 100:
        return Fraction(1)
    denominator = (2*width+1)**(4*gaps+2) * 2**(gaps+1)
    return Fraction(half_shared_paths(width).count(gaps), denominator)


@lru_cache(maxsize=3)
def first_length(percent):
    """First planned model length with >=99% perfect recovery and a passing bound."""
    for n in range(12, 201):
        if (100*(1-chance(n-1, percent))**12 >= 99 and
                100*lower_tail((n-1,)*24, 12) < 1):
            return n
    return None


def theory(percent, length):
    p = chance(length-1, percent)
    bound = lower_tail((length-1,)*24, 12)
    return dict(local_false_probability=float(p), local_exact_probability=float((1-p)**12),
                tail_bound=float(bound), always_pass=100*bound < 1, first99=first_length(percent))


def verify(data, truth, predictions):
    """Post-prediction check of the assumptions used in the calculation."""
    ranks = [sorted(range(24), key=data[s].__getitem__) for s in ("A", "B")]
    aligned = set(zip(*ranks, strict=True))
    gold = set(map(tuple, truth["pairs"]))
    compatible = {(i, j) for i, j in aligned if peak(data["A"][i], data["B"][j]) <= 400}
    def answer(name):
        return set(map(tuple, predictions[name]["pairs"]))

    if not (len(gold) == 12 and gold <= compatible == answer("local") <= answer("raw") <= aligned):
        raise ValueError("Unexpected partner, missing candidate or incorrect local screen")
    length = len(data["A"][0])
    bound = lower_tail((length-1,)*24, 12)
    if 100*bound < 1 and answer("new") != compatible:
        raise ValueError("The set-level check cannot veto these candidates")
    return len(compatible-gold)
