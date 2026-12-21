"""Can a known clock and a known overlap count identify shared events?

From the repository root run python3 -I experiments/known_clock.py.
Only synthetic microsecond timestamps and the Python standard library are used.
"""
import json
import sys
from itertools import accumulate
from pathlib import Path
from random import Random

SEEDS = tuple(range(10001, 10065))
OFFSET = 7_000_000
CASES = ("clock_aligned", "clock_flipped", "clock_balanced_a", "clock_balanced_b")


def history(seed, case):
    """Return observations separately from physical times and event identities."""
    order = list(range(24))
    Random(f"{seed}/conditions").shuffle(order)
    mixed = set(order[12:])
    shared = {
        "clock_aligned": set(order[:12]),
        "clock_flipped": mixed,
        "clock_balanced_a": set(order[:6] + order[12:18]),
        "clock_balanced_b": set(order[6:12] + order[18:]),
    }[case]
    program = Random(f"{seed}/known-program")
    signs = Random(f"{seed}/sign")
    nominal, direction = [], []
    for i in range(24):
        gaps = [80_000 + 3_000*i] + [program.randint(80_000, 160_000) for _ in range(4)]
        nominal.append(list(accumulate(gaps, initial=10_000_000 + 4_000_000*i)))
        direction.append(signs.choice((-1, 1)))

    data, physical, events, start_errors = {}, {}, {}, {}
    for side, polarity, clock in (("A", 1, 0), ("B", -1, OFFSET)):
        timing = Random(f"{seed}/known-timing/{side}")
        clicks = Random(f"{seed}/known-clicks/{side}")
        local = list(range(24))
        Random(f"{seed}/known-order/{side}").shuffle(local)
        data[side], physical[side], events[side], start_errors[side] = [], [], [], []
        for i in local:
            s = polarity * direction[i]
            # Changing the physical emission by 4 ms reverses the signed
            # component of the measurement error. Their sum stays fixed.
            delay = 0 if i in shared else s*4000
            error = (s if i in shared else -s)*2000 + timing.randint(-1000, 1000)
            emitted = [t + delay for t in nominal[i]]
            accumulated = accumulate((timing.randint(-200, 200) for _ in range(5)), initial=error)
            data[side].append([t + clock + e + (clicks.randint(-200, 200) if i in mixed else 0)
                               for t, e in zip(emitted, accumulated, strict=True)])
            physical[side].append(emitted)
            events[side].append(f"{'shared' if i in shared else side}-{i}")
            start_errors[side].append(error)

    lookup = {e: j for j, e in enumerate(events["B"])}
    pairs = [[i, lookup[e]] for i, e in enumerate(events["A"]) if e in lookup]
    truth = dict(events=events, pairs=pairs, physical_us=physical, start_errors_us=start_errors,
                 mixed_positions=sorted(mixed), shift_us=OFFSET, ppm=0)
    check_physics(truth)
    return data, truth


def check_physics(truth):
    a, b = (truth["physical_us"][s] for s in ("A", "B"))
    shared = {(i, j) for i, x in enumerate(a) for j, y in enumerate(b) if x == y}
    if len(shared) != 12 or shared != set(map(tuple, truth["pairs"])):
        raise ValueError("Ledger disagrees with common physical series")
    for x, y in zip(sorted(a), sorted(b), strict=True):
        if x != y and {v-u for u, v in zip(x, y, strict=True)} not in ({8000}, {-8000}):
            raise ValueError("Expected a signed 8 ms emission difference")
    common = {t for x in a for t in x} & {t for y in b for t in y}
    if len(common) != 12*6:
        raise ValueError("Unexpected common physical clicks")


def predictions(data):
    from clock_twins import match
    from interval_energy import apply_gate

    nearest = {(i, min(range(len(data["B"])),
                       key=lambda j: abs(data["B"][j][0] - OFFSET - a[0])))
               for i, a in enumerate(data["A"])}
    offset, calls, _, _ = match(data)
    raw = dict(pairs=sorted(calls), offset_s=offset)
    return {"nearest_known_clock": nearest, "rhythm": calls,
            "energy": set(apply_gate(data, raw)["pairs"])}


def verify_bound(answer, first, second):
    """A fixed answer cannot match two disjoint sets of true pairs."""
    if first & second:
        raise ValueError("The two ledgers have a common true pair")
    hits = len(answer & first) + len(answer & second)
    errors = len(answer - first) + len(answer - second)
    if hits > len(answer) or errors < len(answer):
        raise ValueError("Complementary-ledger bound violated")


def run():
    totals = {}
    for seed in SEEDS:
        observations, ledgers = [], []
        for case in CASES:
            data, truth = history(seed, case)
            observations.append(json.dumps(data).encode())
            ledgers.append(set(map(tuple, truth["pairs"])))
        if len(set(observations)) != 1:
            raise ValueError(f"Different observations on seed {seed}")
        # One prediction per method. Only the evaluator sees the ledgers.
        for method, answer in predictions(json.loads(observations[0])).items():
            for i in (0, 2):
                verify_bound(answer, ledgers[i], ledgers[i+1])
            for case, gold in zip(CASES, ledgers, strict=True):
                row = totals.setdefault((method, case), [0, 0, 0])
                row[0] += len(answer & gold)
                row[1] += len(answer - gold)
                row[2] += 24 - len(answer)
    print("method,history,tp,fp,abstentions")
    for (method, case), counts in totals.items():
        print(method, case, *counts, sep=",")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    run()
