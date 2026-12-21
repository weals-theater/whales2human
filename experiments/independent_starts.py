"""Synthetic two-recorder ambiguity with independent uniform start errors.

Run python3 -I experiments/independent_starts.py from the repository root.
All internal times are integer microseconds. No recording files are used.
"""
import sys
from collections import Counter
from itertools import accumulate
from pathlib import Path
from random import Random

SEEDS = tuple(range(11001, 11065))
DELAYS = (1000, 3000, 5000, 6001)
OFFSET = 7_000_000
WIDTH = 3000


def nominal(i):
    return 10_000_000 + 4_000_000*i


def history(seed, delay):
    if delay not in DELAYS:
        raise ValueError("Unplanned delay")
    coin = Random(f"{seed}/shared-position")
    shared = {2*g + coin.randrange(2) for g in range(12)}
    program = Random(f"{seed}/templates-independent")
    templates = []
    for i in range(24):
        gaps = [80_000 + 3000*i] + [program.randint(80_000, 160_000) for _ in range(4)]
        templates.append(list(accumulate(gaps, initial=nominal(i))))

    data, physical, events = {}, {}, {}
    starts, intervals, clicks = {}, {}, {}
    for side, clock in (("A", 0), ("B", OFFSET)):
        onset = Random(f"{seed}/onsets/{side}")
        gap = Random(f"{seed}/intervals/{side}")
        click = Random(f"{seed}/marks/{side}")
        order = list(range(24))
        Random(f"{seed}/permutation/{side}").shuffle(order)
        for table in (data, physical, events, starts, intervals, clicks):
            table[side] = []
        for i in order:
            lag = delay if side == "B" and i not in shared else 0
            times = [t+lag for t in templates[i]]
            start = onset.randint(-WIDTH, WIDTH)
            errors = [click.randint(-200, 200) if i >= 12 else 0 for _ in times]
            interval_errors = [gap.randint(-200, 200) for _ in range(5)]
            drift = accumulate(interval_errors, initial=start)
            data[side].append([t+clock+e+u for t, e, u in zip(times, errors, drift, strict=True)])
            physical[side].append(times)
            events[side].append(f"{'shared' if i in shared else side}-{i}")
            starts[side].append(start)
            intervals[side].append(interval_errors)
            clicks[side].append(errors)

    lookup = {e: j for j, e in enumerate(events["B"])}
    pairs = [[i, lookup[e]] for i, e in enumerate(events["A"]) if e in lookup]
    return data, dict(events=events, pairs=pairs, physical_us=physical,
                      start_errors_us=starts, gap_errors_us=intervals, click_errors_us=clicks,
                      mixed_positions=list(range(12, 24)), shift_us=OFFSET, ppm=0, delay_us=delay)


def overlap_probability(delay):
    width = 2*WIDTH + 1
    return (max(0, width-delay) / width)**2


def assisted_choices(b_rows, b_click_errors, delay):
    """Extra-information reference. No start errors, labels or emission times."""
    order = sorted(range(len(b_rows)), key=b_rows.__getitem__)
    for first in range(0, 24, 2):
        ids = order[first:first+2]
        residuals = [b_rows[j][0]-OFFSET-nominal(first+k)-b_click_errors[j][0]
                     for k, j in enumerate(ids)]
        choices = []
        for candidate in (0, 1):
            # Each of the two assignments implies an independent pair of start errors.
            errors = [r - (0 if k == candidate else delay) for k, r in enumerate(residuals)]
            if all(abs(e) <= WIDTH for e in errors):
                choices.append(ids[candidate])
        if not choices:
            raise ValueError("No feasible assignment")
        yield ids, choices


def evaluate_choices(data, truth):
    """Score after prediction. Check every click under the alternative assignment."""
    delay = truth["delay_us"]
    gold = {j for _, j in truth["pairs"]}
    template = sorted(truth["physical_us"]["A"])
    rank = {j: i for i, j in enumerate(sorted(range(24), key=data["B"].__getitem__))}
    ambiguous = forced_errors = 0
    for ids, choices in assisted_choices(data["B"], truth["click_errors_us"]["B"], delay):
        if len(set(ids) & gold) != 1 or len(set(choices) & gold) != 1:
            raise ValueError("Missing or inconsistent true assignment")
        forced_errors += choices[0] not in gold  # first chronological position on a tie
        if len(choices) == 2:
            ambiguous += 1
            for j in ids:
                change = delay if j in gold else -delay
                old = truth["start_errors_us"]["B"][j]
                new = old-change
                if abs(new) > WIDTH:
                    raise ValueError("Infeasible alternative start error")
                lag = delay if j in gold else 0
                errors = accumulate(truth["gap_errors_us"]["B"][j], initial=new)
                clicks = truth["click_errors_us"]["B"][j]
                alternative = [t+lag+OFFSET+e+q for t, e, q in
                               zip(template[rank[j]], errors, clicks, strict=True)]
                if alternative != data["B"][j]:
                    raise ValueError("Alternative changes a timestamp")
    return ambiguous, forced_errors


def predict(data):
    from clock_twins import match
    from interval_energy import apply_gate as previous
    from leave_one_out import apply_gate
    offset, pairs, _, _ = match(data)
    raw = dict(pairs=sorted(pairs), offset_s=offset)
    return dict(previous=previous(data, raw)["pairs"], new=apply_gate(data, raw)["pairs"])


def run():
    print("delay_us,blocks,p_ambiguous,ambiguous,assisted_certain,forced_errors,"
          "previous_tp,previous_fp,new_tp,new_fp")
    for delay in DELAYS:
        counts = Counter()
        for seed in SEEDS:
            data, truth = history(seed, delay)
            predictions = predict(data)
            ambiguous, errors = evaluate_choices(data, truth)
            counts.update(ambiguous=ambiguous, errors=errors)
            gold = set(map(tuple, truth["pairs"]))
            for method, answer in predictions.items():
                found = set(map(tuple, answer))
                counts[method+"_tp"] += len(found & gold)
                counts[method+"_fp"] += len(found - gold)
        blocks = len(SEEDS)*12
        print(delay, blocks, f"{overlap_probability(delay):.6f}", counts["ambiguous"],
              blocks-counts["ambiguous"], counts["errors"], counts["previous_tp"],
              counts["previous_fp"], counts["new_tp"], counts["new_fp"], sep=",")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    run()
