"""Check separation.md independently from the primary classification code.

Run from the repository root with FIRST OLDER LOW_A LOW_B as private directories.
Differences are fitted-label score minus control score, by encounter.
"""
from fractions import Fraction as F
from math import ceil
from pathlib import Path
from statistics import mean
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check as c
from check_ranges import verify
from remaining_check import verify as verify_remaining
from repeat_peak import brief


def distance(m):
    def delay(name, t):
        return F(m["y"+name]) + F(m["v"+name])*(t-F(m[name]))
    separation = max(delay("b", t)-delay("a", t) for t in (m["start"], m["end"]))
    d = 60 + ceil(separation)
    # Outermost side probes at +/-20 ms and half-width 3 ms on each side.
    assert (d-separation-46)*c.RATE/1000 > 40
    return d


def separation(i, t, meta, d, n):
    """Unused filtered samples strictly between the last old and first new window."""
    def edge(line, sign, shift, upper):
        a, b = c.bounds(i, t, meta, line, sign, shift)
        return b+20 if upper else a-19

    assert edge("b", -1, -20, False) >= 0
    assert edge("a", -1, 20, True) < i-197
    assert edge("a", 1, -20, False) > i+197
    assert edge("b", 1, d+20, True) < n
    gap = edge("a", 1, d-20, False)-edge("b", 1, 20, True)-1
    assert gap > 0
    return gap


def rank(halves):
    (train, a), (test, b) = [c.pair(rows, 6) for rows in halves]
    if min(*a[:2], *b[:2]) < 3:
        return a+b, None
    direction = sum(x[3]-y[3] for x, y in train) / len(train)
    votes = [np.dot(direction, x[3]-y[3]) for x, y in test]
    points = sum(2 if z > 1e-12 else 0 if z < -1e-12 else 1 for z in votes)
    return a+b, F(points, 2*len(test))


def audit(key, folder, m):
    y = c.read(folder, m)
    db, peaks = c.anchors(y, m)
    d = distance(m)
    gap = min(separation(i, t, m, d, len(y)) for i, t in peaks)
    mid = F(m["start"]+m["end"], 2)
    vectors, result = {}, {}
    print("gap", key, "peaks", len(peaks), "shift-ms", d, "unused-samples-min", gap)
    for name, sign, shift in (("fitted", 1, 0), ("shift35", 1, 35),
                              ("later", 1, d), ("mirror", -1, 0)):
        halves = [[], []]
        for i, t in peaks:
            if abs(t-mid) < 1:
                continue
            k = c.label(db, i, t, m, sign, shift)
            if k in (1, 2):
                if i not in vectors:
                    vectors[i] = brief(y, i)
                halves[int(t >= mid)].append((i, k, db[i], vectors[i]))
        counts, v = rank(halves)
        print(key, name, *counts, "-" if v is None else v)
        result[name] = v
    return result


def report(panel, items):
    print(panel, len(items), "encounters")
    for joint in (False, True):
        for k in ("shift35", "later", "mirror"):
            shared = [(r["fitted"], r[k]) for r in items
                      if None not in (r.values() if joint else [r["fitted"], r[k]])]
            diff = [a-b for a, b in shared]
            values = [*map(mean, zip(*shared)), mean(diff)] if shared else []
            if len(diff) > 1:
                values.extend(c.omissions(diff))
            print("all-four" if joint else "paired", k, len(shared), c.show(values))


def main(args):
    if not __debug__ or len(args) != 4:
        raise SystemExit("Run with assertions and four cache directories")
    m = dict(a=0, b=0, va="0.6", vb="0.5", ya="30.2", yb="71.2", start=0, end=1)
    assert distance(m) == 101 and separation(c.RATE, F(0), m, 101, 2*c.RATE) > 0
    first, older, low_a, low_b = map(Path, args)
    primary, secondary = verify(first, older), verify_remaining(low_a, low_b)
    print("id label earlyA earlyB pairs lateA lateB pairs short-score")
    panels = {}
    for name, (root, items) in (("first", primary["first"]), ("older", primary["older"]),
                                ("lowA", secondary["first"]), ("lowB", secondary["older"])):
        panels[name] = [audit(name+str(r["encounter"]), root, r) for r in items]
    print("support control n fitted control difference omission-min omission-max")
    report("first", panels["first"])
    report("older", panels["older"])
    report("remaining", panels["lowA"] + panels["lowB"])


if __name__ == "__main__":
    main(sys.argv[1:])
