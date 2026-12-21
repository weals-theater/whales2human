"""Two physical histories with identical timestamp inputs for two_tag_order.copies.

Run from the repository root with python3 -I experiments/clock_twins.py.
Synthetic microsecond timestamps only. No data files or external packages required.
"""
import json
import sys
from itertools import accumulate, pairwise
from pathlib import Path
from random import Random

SEEDS = tuple(range(7001, 7065))
LAG_US = 7_000_000


def schedule(seed, shared, mixed):
    """Return observations and a separate physical event ledger, both in local row order."""
    templates = Random(f"{seed}/program")
    program = [(10_000_000 + 4_000_000*i,
                [80_000 + 3_000*i] + [templates.randint(80_000, 160_000) for _ in range(4)])
               for i in range(24)]
    data, events, physical = {}, {}, {}
    for side in ("A", "B"):
        timing = Random(f"{seed}/timing/{side}")
        clicks = Random(f"{seed}/clicks/{side}")
        order = list(range(len(program)))
        Random(f"{seed}/order/{side}").shuffle(order)
        clock = LAG_US if shared and side == "B" else 0
        delay = LAG_US if not shared and side == "B" else 0
        data[side], events[side], physical[side] = [], [], []
        for i in order:
            start, gaps = program[i]
            nominal = list(accumulate(gaps, initial=start + delay))
            errors = list(accumulate((timing.randint(-200, 200) for _ in gaps),
                                     initial=timing.randint(-3000, 3000)))
            # In the split history the two sources independently realize the program.
            # In the shared history the same perturbations arise during measurement.
            emitted = nominal if shared else [t + e for t, e in zip(nominal, errors)]
            measured = [t + clock + (e if shared else 0) +
                        (clicks.randint(-200, 200) if mixed else 0)
                        for t, e in zip(emitted, errors)]
            physical[side].append(emitted)
            events[side].append(f"{'shared' if shared else side}-{i}")
            data[side].append(measured)

    # Compare all 24 x 24 emission spans on the common physical timescale.
    separation = min(max(b[0] - a[-1], a[0] - b[-1])
                     for a in physical["A"] for b in physical["B"])
    if not shared and separation <= 0:
        raise ValueError("The disjoint schedules overlap")
    index = {event: j for j, event in enumerate(events["B"])}
    pairs = [[i, index[e]] for i, e in enumerate(events["A"]) if e in index]
    truth = dict(events=events, pairs=pairs, physical_us=physical, ppm=0,
                 shift_us=LAG_US if shared else 0, min_separation_us=None if shared else separation)
    return data, truth


def match(data):
    from two_tag_order import copies

    def rows(times):
        return sorted((dict(row=i, t=row[0]/1e6, gaps=[(v-u)/1e6 for u, v in pairwise(row)])
                       for i, row in enumerate(times)), key=lambda r: r["t"])

    offset, calls, _, votes, decoys = copies(rows(data["A"]), rows(data["B"]),
                                            tolerance=0.001, drop_ambiguous=True)
    pairs = {(r["row_a"], r["row_b"]) for r in calls}
    return offset if decoys else None, pairs, votes, decoys


def check(mixed):
    offsets = hits = errors = empty = 0
    distances, votes = [], []
    for seed in SEEDS:
        common, shared = schedule(seed, shared=True, mixed=mixed)
        separate, split = schedule(seed, shared=False, mixed=mixed)
        if json.dumps(common).encode() != json.dumps(separate).encode():
            raise ValueError(f"Observable timestamps differ for seed {seed}")
        # One call per identical input. Score the same answer against both ledgers.
        offset, pairs, support, decoys = match(common)
        hits += len(pairs.intersection(map(tuple, shared["pairs"])))
        errors += len(pairs.difference(map(tuple, split["pairs"])))
        offsets += offset == 7
        empty += offset == 7 and decoys == (0, 0)
        distances.append(split["min_separation_us"])
        votes.append(support)
    print("mixed" if mixed else "intervals", f"sets={len(SEEDS)} +7s={offsets}",
          f"+7s_with_both_decoys_empty={empty} votes={min(votes)}..{max(votes)}",
          f"shared_TP={hits} split_FP={errors} min_separation_us={min(distances)}")


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    check(mixed=False)
    check(mixed=True)
