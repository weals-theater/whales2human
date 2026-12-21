"""Filter an existing rhythm proposal using only the two timestamp arrays."""
from itertools import pairwise

from interval_energy import transitions
from length_gate import lower_tail


def peak(a, b):
    """Largest absolute gap difference in integer microseconds."""
    return max(abs((v-u)-(y-x)) for (x, y), (u, v) in
               zip(pairwise(a), pairwise(b), strict=True))


def measure(data, pairs):
    def starts(subset):
        return sorted((data["A"][i][0], data["B"][j][0]) for i, j in subset)

    times = starts(pairs)
    offsets = [y-x for x, y in times]
    # Exact test for unit rate over all pairwise start differences.
    compatible = bool(offsets) and max(offsets)-min(offsets) <= 12_800
    selected, lengths = [], []
    for pair in pairs:
        i, j = pair
        a, b = data["A"][i], data["B"][j]
        lengths.append(len(a)-1)
        if peak(a, b) <= 400:
            selected.append(pair)

    w = len(pairs)-len(selected)
    tail = lower_tail(tuple(sorted(lengths)), w) if pairs else None
    good, steps = transitions(times)
    kept, remaining = transitions(starts(selected))
    stats = dict(compatible=compatible, witnesses=w, selected=len(selected),
                 tail=float(tail) if tail is not None else None,
                 tail_ok=tail is not None and 100*tail < 1,
                 consistent=good, transitions=steps,
                 selected_consistent=kept, selected_transitions=remaining)
    return selected, stats


def decide(raw, measurements, local=False):
    selected, stats = measurements
    if raw["offset_s"] is None:
        reason = "original_abstention"
    elif len(raw["pairs"]) < 5:
        reason = "too_few_pairs"
    elif 10*stats["consistent"] < 9*stats["transitions"]:
        reason = "inconsistent_starts"
    elif not stats["compatible"]:
        reason = "incompatible_starts"
    elif not local and not stats["tail_ok"]:
        reason = "insufficient_evidence"
    elif len(selected) < 5:
        reason = "too_few_selected"
    elif 10*stats["selected_consistent"] < 9*stats["selected_transitions"]:
        reason = "inconsistent_selected_starts"
    else:
        reason = "kept" if len(selected) == len(raw["pairs"]) else "partial"
    keep = reason in ("kept", "partial")
    return dict(offset_s=raw["offset_s"] if keep else None, pairs=selected if keep else [],
                reason=reason, **stats)


def apply_gate(data, raw, local=False):
    """local=True disables only the set-level lower-tail check."""
    return decide(raw, measure(data, raw["pairs"]), local)
