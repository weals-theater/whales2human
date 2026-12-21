"""Compact reproduction for series-length.md. No recordings or packages.

Run python3 -I -B experiments/check_series_length.py from the repository root.
"""
import sys
from collections import Counter
from pathlib import Path
from random import Random

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_noise_swaps import BASE, generate as original_grid, grid
from clock_twins import match
from leave_one_out import apply_gate as earlier
from length_gate import apply_gate, lower_tail
from quiet_half import apply_gate as previous
from series_length import LENGTHS, SEEDS, check_proposals, history, theory

LENGTH_CASES = {f"length_{n}": n for n in LENGTHS}
CASES = (*BASE, "pool_12", *LENGTH_CASES)
METHODS = ("raw", "earlier", "old", "new", "local")


def generate(case, seed):
    if case in LENGTH_CASES:
        return history(seed, LENGTH_CASES[case])
    if case in BASE:
        return original_grid(case, seed)
    if case != "pool_12":
        raise ValueError("Unexpected case")
    # Repeat the six-click grid mixture with the new seeds.
    data = grid(seed, False, False)
    mixed = grid(seed, True, True)
    order = list(range(24))
    Random(f"{seed}/pool").shuffle(order)
    shared = set(order[:12])
    ranks = [sorted(range(24), key=data[s].__getitem__) for s in ("A", "B")]
    pairs = []
    for p, (i, j) in enumerate(zip(*ranks, strict=True)):
        if p in shared:
            data["A"][i], data["B"][j] = mixed["A"][i], mixed["B"][j]
            pairs.append([i, j])
    return data, dict(pairs=pairs, shift_us=7_000_000)


def predict(data):
    offset, pairs, _, _ = match(data)
    raw = dict(pairs=sorted(pairs), offset_s=offset)
    return dict(raw=raw, earlier=earlier(data, raw), old=previous(data, raw),
                new=apply_gate(data, raw), local=apply_gate(data, raw, local=True))


def run():
    metrics = [f"{method}_{k}" for method in METHODS for k in ("tp", "fp", "abstain", "plus7")]
    limits = ("s400", "s999", "s1000", "conditional", "direct_probability", "max_tail",
              "passed999", "passed1000", "boundary", "direct999", "raw_direct")
    print("case", *metrics, "transfer_sets", *limits, sep=",")
    for case in CASES:
        counts = Counter()
        for seed in SEEDS:
            data, truth = generate(case, seed)
            answers = predict(data)
            gold = set(map(tuple, truth["pairs"]))
            for method, result in answers.items():
                pairs = set(map(tuple, result["pairs"]))
                counts[method+"_tp"] += len(pairs & gold)
                counts[method+"_fp"] += len(pairs - gold)
                counts[method+"_abstain"] += len(data["A"])-len(pairs)
                counts[method+"_plus7"] += result["offset_s"] == 7
            counts["transfer_sets"] += answers["new"]["transfer"]
            if case in LENGTH_CASES:
                counts.update(check_proposals(data, truth, answers["raw"]))
                if answers["new"]["rate_ppm"] != 0:
                    raise ValueError("Non-unit fitted rate in prefix comparison")
        if case in LENGTH_CASES:
            length = LENGTH_CASES[case]
            counts.update(theory(length))
            # Post-run explanation for these 12/12 sets, never used in predict().
            counts["max_tail"] = float(lower_tail((length-1,)*24, 12))
        print(case, *(counts[k] for k in metrics), counts["transfer_sets"],
              *(counts.get(k, "") for k in limits), sep=",")


if __name__ == "__main__":
    run()
