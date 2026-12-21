"""Reproduce the likelihood-ratio rule and the mirrored noise experiment.

Run python3 -I -B experiments/check_mirror_noise.py from the repository root.
All times are integer microseconds. No recordings or third-party packages.
"""
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_series_length import BASE, generate as grid_case
from clock_twins import match
from compatible_gate import apply_gate as previous
from leave_one_out import apply_gate as earlier
from length_gate import apply_gate as length
from mirror_noise import MIRRORS, SEEDS, best, history, theory, verify
from odds_gate import decide, measure

CASES = (*BASE, "pool_12", *MIRRORS)
METHODS = ("raw", "earlier", "length", "old", "new", "local")


def generate(case, seed):
    if case in MIRRORS:
        return history(seed, *MIRRORS[case])
    return grid_case(case, seed)


def predict(data):
    offset, pairs, _, _ = match(data)
    raw = dict(pairs=sorted(pairs), offset_s=offset)
    stats = measure(data, raw["pairs"])
    return dict(raw=raw, earlier=earlier(data, raw), length=length(data, raw),
                old=previous(data, raw), new=decide(data, raw, stats),
                local=decide(data, raw, stats, local=True))


def run():
    fields = [f"{m}_{k}" for m in METHODS for k in ("tp", "fp", "abstain", "plus7", "perfect")]
    model = ["direct_probability", "local_perfect_probability", "transfer_if_all_direct",
             "perfect_probability", "percent", "peak_clicks", "peak_probability", "upper_after_200",
             "reaches_99", "global_bound"]
    writer = csv.DictWriter(sys.stdout, fieldnames=["case", *fields, *model], lineterminator="\n")
    writer.writeheader()
    for case in CASES:
        counts = Counter()
        for seed in SEEDS:
            data, truth = generate(case, seed)
            answers = predict(data)
            if case in MIRRORS:
                verify(data, truth, answers)
            gold = set(map(tuple, truth["pairs"]))
            for method, result in answers.items():
                pairs = set(map(tuple, result["pairs"]))
                counts[method+"_tp"] += len(pairs & gold)
                counts[method+"_fp"] += len(pairs - gold)
                counts[method+"_abstain"] += len(data["A"])-len(pairs)
                counts[method+"_plus7"] += result["offset_s"] == 7
                counts[method+"_perfect"] += pairs == gold
        extra = {}
        if case in MIRRORS:
            percent, clicks = MIRRORS[case]
            extra.update(theory(percent, clicks))
            extra.update(best(percent))
            extra["peak_clicks"] = extra.pop("clicks")
            extra["peak_probability"] = extra.pop("perfect")
        writer.writerow(dict(case=case, **counts, **extra))


if __name__ == "__main__":
    run()
