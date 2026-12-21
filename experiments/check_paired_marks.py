"""Reproduce the paired mark-error controls and the two crossed grid contrasts.

Run python3 -I -B experiments/check_paired_marks.py from the repository root.
All times are integer microseconds. No recordings or third-party packages.
"""
import csv
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_noise_swaps import BASE, generate as grid_case
from clock_twins import match
from compatible_gate import decide, measure
from interval_energy import apply_gate as full
from length_gate import apply_gate as previous
from paired_marks import CROSS, SEEDS, history, theory, verify
from quiet_half import apply_gate as half

CASES = (*BASE, "blend_2", "blend_12", *CROSS)
METHODS = ("raw", "energy", "earlier", "old", "new", "local")


def generate(case, seed):
    if case in CROSS:
        return history(seed, *CROSS[case])
    return grid_case(case, seed)


def predict(data):
    offset, pairs, _, _ = match(data)
    raw = dict(pairs=sorted(pairs), offset_s=offset)
    stats = measure(data, raw["pairs"])
    return dict(raw=raw, energy=full(data, raw), earlier=half(data, raw),
                old=previous(data, raw), new=decide(raw, stats),
                local=decide(raw, stats, local=True))


def run():
    fields = [f"{m}_{k}" for m in METHODS for k in ("tp", "fp", "abstain", "plus7", "perfect")]
    model = ["local_false_probability", "local_exact_probability", "tail_bound",
             "always_pass", "first99"]
    writer = csv.DictWriter(sys.stdout, fieldnames=["case", *fields, *model], lineterminator="\n")
    writer.writeheader()
    for case in CASES:
        counts = Counter()
        for seed in SEEDS:
            data, truth = generate(case, seed)
            answers = predict(data)
            if case in CROSS:
                verify(data, truth, answers)
            gold = set(map(tuple, truth["pairs"]))
            for method, result in answers.items():
                pairs = set(map(tuple, result["pairs"]))
                counts[method+"_tp"] += len(pairs & gold)
                counts[method+"_fp"] += len(pairs - gold)
                counts[method+"_abstain"] += len(data["A"])-len(pairs)
                counts[method+"_plus7"] += result["offset_s"] == 7
                counts[method+"_perfect"] += pairs == gold
        extra = theory(*CROSS[case]) if case in CROSS else {}
        writer.writerow(dict(case=case, **counts, **extra))


if __name__ == "__main__":
    run()
