"""Likelihood-ratio post-filter on proposed pairs, with no event labels or priors."""
from functools import lru_cache

from compatible_gate import peak
from interval_energy import transitions
from length_gate import paths


@lru_cache(maxsize=1024)
def ratio(witnesses, quiet_gaps):
    """Return the strict decision and a display value. Keep the comparison exact."""
    # Conditional on R <= 999, the two hypotheses assign witness probabilities
    # q and q/2. A non-witness contributes 2*S400/(S999+S400).
    num, den = 2**witnesses, 1
    for gaps in quiet_gaps:
        quiet = paths(400, 200).count(gaps)
        passed = paths(999, 200).count(gaps)
        num *= 2*quiet
        den *= quiet + passed
    return num > den, num/den


def measure(data, pairs):
    times = sorted((data["A"][i][0], data["B"][j][0]) for i, j in pairs)
    offsets = [b-a for a, b in times]
    compatible = bool(offsets) and max(offsets)-min(offsets) <= 12_800
    good, steps = transitions(times)
    direct, eligible, quiet_gaps = [], [], []
    for pair in pairs:
        i, j = pair
        a, b = data["A"][i], data["B"][j]
        worst = peak(a, b)
        if worst > 999:
            continue
        eligible.append(pair)
        if worst > 400:
            direct.append(pair)
        else:
            quiet_gaps.append(len(a)-1)

    extend, value = ratio(len(direct), tuple(sorted(quiet_gaps))) if eligible else (False, None)
    stats = dict(compatible=compatible, consistent=good, transitions=steps,
                 eligible=len(eligible), witnesses=len(direct), ratio=value)
    return direct, eligible, extend, stats


def decide(data, raw, measurements, local=False):
    direct, eligible, extend, stats = measurements
    transfer = not local and extend and len(direct) >= 5
    selected = eligible if transfer else direct
    starts = sorted((data["A"][i][0], data["B"][j][0]) for i, j in selected)
    good, steps = transitions(starts)
    if raw["offset_s"] is None:
        reason = "original_abstention"
    elif len(raw["pairs"]) < 5:
        reason = "too_few_pairs"
    elif 10*stats["consistent"] < 9*stats["transitions"]:
        reason = "inconsistent_starts"
    elif not stats["compatible"]:
        reason = "incompatible_starts"
    elif len(direct) < 5:
        reason = "too_few_witnesses"
    elif 10*good < 9*steps:
        reason = "inconsistent_selected_starts"
    else:
        reason = "kept" if len(selected) == len(raw["pairs"]) else "partial"
    keep = reason in ("kept", "partial")
    return dict(offset_s=raw["offset_s"] if keep else None, pairs=selected if keep else [],
                reason=reason, transfer=keep and transfer, selected=len(selected),
                selected_consistent=good, selected_transitions=steps, **stats)


def apply_gate(data, raw, local=False):
    """local=True accepts only direct evidence and skips set-wide transfer."""
    return decide(data, raw, measure(data, raw["pairs"]), local)
