"""Reproduce the target, crossed and mixture checks in noise-swaps.md.

Run python3 -I -B experiments/check_noise_swaps.py from the repository root.
Only the standard library and synthetic integer timestamps are used.
"""
import sys
from collections import Counter
from itertools import accumulate
from pathlib import Path
from random import Random

sys.path.insert(0, str(Path(__file__).resolve().parent))
from clock_twins import match
from interval_energy import apply_gate as full
from leave_one_out import apply_gate as previous
from noise_swaps import DELAYS, SEEDS, evaluate, feasible, history, witness
from quiet_half import apply_gate as lower_half

BASE = ("null_mixed200", "shared_gap200", "shared_mixed200", "null_gap200")
SWAPS = {f"swap_{d}": d for d in DELAYS}
CASES = (*BASE, "blend_2", "blend_12", *SWAPS)
METHODS = ("raw", "earlier", "old", "new", "local")


def grid(seed, shared, mixed):
    """Reproduce the original grid benchmark with separate random streams.

    In a shared set the two devices measure the same realized rhythm.
    In a null set two independent realizations follow one dictionary.
    """
    dictionary = Random(f"{seed}/dictionary")
    templates = [[dictionary.randint(70_000, 180_000) for _ in range(5)] for _ in range(24)]
    data = {}
    for side, origin in (("A", 10), ("B", 17)):
        starts = Random(f"{seed}/tight/{side}")
        jitter_side = "A" if shared else side
        jitter = Random(f"{seed}/jitter/{jitter_side}")
        width = 300 if shared else 200
        timed = []
        for i, template in enumerate(templates):
            start = (origin + 4*i)*1_000_000 + starts.randint(-3000, 3000)
            gaps = [jitter.randint(max(70_000, t-width), min(180_000, t+width)) for t in template]
            timed.append((start, gaps))
        Random(f"{seed}/order/{side}").shuffle(timed)
        gap = Random(f"{seed}/unique-gap/{side}")
        mark = Random(f"{seed}/unique-click/{side}")
        observed = []
        for start, gaps in timed:
            if shared:
                gaps = [t+gap.randint(-200, 200) for t in gaps]
            row = list(accumulate(gaps, initial=start))
            if mixed:
                row = [t+mark.randint(-200, 200) for t in row]
            observed.append(row)
        data[side] = observed
    return data


def generate(case, seed):
    if case in SWAPS:
        return history(seed, SWAPS[case])
    if case in BASE:
        shared = case.startswith("shared")
        data = grid(seed, shared, "mixed" in case)
        other = set() if shared else set(range(24))
    else:
        data = grid(seed, True, False)
        different = grid(seed, False, True)
        order = list(range(24))
        Random(f"{seed}/mixed-positions").shuffle(order)
        other = set(order[:int(case.split("_")[1])])
        for side, rows in data.items():
            for p, i in enumerate(sorted(range(24), key=rows.__getitem__)):
                if p in other:
                    rows[i] = different[side][i]
    ranks = [sorted(range(24), key=data[s].__getitem__) for s in ("A", "B")]
    pairs = [[i, j] for p, (i, j) in enumerate(zip(*ranks, strict=True)) if p not in other]
    return data, dict(pairs=pairs, shift_us=0 if len(other) == 24 else 7_000_000)


def predict(data):
    offset, pairs, _, _ = match(data)
    raw = dict(pairs=sorted(pairs), offset_s=offset)
    return dict(raw=raw, earlier=full(data, raw), old=previous(data, raw),
                new=lower_half(data, raw), local=lower_half(data, raw, local=True))


def example(data, truth):
    """Show one exchange, using zero-based chronological positions."""
    delay = truth["delay_us"]
    forced, possible, ways = feasible(data, delay)
    gold = set(map(tuple, truth["pairs"]))
    ranks = [sorted(range(24), key=data[s].__getitem__) for s in ("A", "B")]
    order = list(zip(*ranks, strict=True))
    remove, add = (min(order.index(pair) for pair in options)
                   for options in (gold-forced, possible-gold))
    alternative = gold - {order[remove]} | {order[add]}
    if not forced <= alternative <= possible or len(alternative) != 12:
        raise ValueError("Invalid alternative ledger")
    print("Shared to separate:", remove, "Separate to shared:", add, "Feasible ledgers:", ways)
    for p in (remove, add):
        i, j = order[p]
        a, b = data["A"][i], data["B"][j]
        print("Position", p, "observations:", a, b)
        print("Alternative:", witness(a, b, 0 if (i, j) in alternative else delay))


def run():
    columns = [f"{m}_{key}" for m in METHODS for key in ("tp", "fp", "abstain", "plus7")]
    print("case", *columns, "ambiguous_sets", "forced", "unavoidable_fp", sep=",")
    for case in CASES:
        counts = Counter()
        for seed in SEEDS:
            data, truth = generate(case, seed)
            predictions = predict(data)
            gold = set(map(tuple, truth["pairs"]))
            for method, answer in predictions.items():
                found = set(map(tuple, answer["pairs"]))
                counts[method+"_tp"] += len(found & gold)
                counts[method+"_fp"] += len(found - gold)
                counts[method+"_abstain"] += len(data["A"])-len(found)
                counts[method+"_plus7"] += answer["offset_s"] == 7
            if case in SWAPS:
                bounds = evaluate(data, truth)
                counts["ambiguous_sets"] += bounds["ledgers"] > 1
                counts["forced"] += bounds["forced"]
                counts["unavoidable_fp"] += bounds["unavoidable_fp"]
        extra = [counts.get(k, "") for k in ("ambiguous_sets", "forced", "unavoidable_fp")]
        print(case, *(counts[k] for k in columns), *extra, sep=",")


if __name__ == "__main__":
    if sys.argv[1:] == ["--example"]:
        example(*history(12001, 3000))
    else:
        run()
