"""T-5220. Check the isolation diagnostic using check.py and both range manifests.

Run from the repository root with FIRST OLDER LOW_A LOW_B, all local caches.
Mask SHA-256 covers one ASCII 0 or 1 for each original peak in time order,
without a newline. Form this mask before considering labels or the central gap.
"""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from statistics import mean
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import check as c
from check_ranges import verify


EDGE = F(1, 100)
HANN = (1 + np.cos(np.pi * np.arange(-197, 198) / 197)) / 2


def isolated(picks, start, end):
    ok = [start + EDGE <= t < end - EDGE for i, t in picks]
    for j, ((i, _), (k, _)) in enumerate(zip(picks, picks[1:])):
        assert k > i
        if k-i < 1974:
            ok[j] = ok[j+1] = False
    return ok


def brief(y, i):
    energy = abs(np.fft.rfft(y[i-197:i+198] * HANN, 2048))**2
    v = np.log([max(sum(energy[b]), 1e-30) for b in c.BINS])
    if max(v) == min(v):
        return np.zeros(15)
    v -= v.mean()
    return v / np.linalg.norm(v)


def overlap(i, t, meta):
    """Post-score diagnostic. Count shared level indices and filtered samples.

    At index k the energy uses k-19 through k+20 inclusive. Ignore shared
    background medians and the earlier filter state. No change to scoring.
    """
    def probes(shift, sides):
        offsets = (-20, -10, 10, 20) if sides else (0,)
        return [c.bounds(i, t, meta, name, 1, shift+j) for name in "ab" for j in offsets]

    main = [probes(0, sides) for sides in (False, True)]
    moved = [probes(35, sides) for sides in (False, True)]
    for group in moved:
        for original in main:
            gap = min(max(a-d, e-b) for a, b in group for e, d in original)
            yield int(gap <= 0), int(gap <= 39)
    for last in (1775, 197):
        for original in main:
            yield (int(any(a <= i+last and b >= i-197 for a, b in original)),
                   int(any(a-19 <= i+last and b+20 >= i-197 for a, b in original)))


def touch(key, n, totals):
    print("touch", key, n, *(f"{a},{b}" for a, b in totals))


def audit(path, meta, panel):
    y = c.read(path, meta)
    db, peaks = c.anchors(y, meta)
    mid = F(meta["start"] + meta["end"], 2)
    mask = isolated(peaks, meta["start"], meta["end"])
    key = panel + str(meta["encounter"])
    digest = sha256(bytes(48 + int(z) for z in mask)).hexdigest()
    print("mask", key, len(peaks), sum(mask), digest)
    signals = {}
    touches = sum((np.array(list(overlap(i, t, meta))) for i, t in peaks),
                  np.zeros((8, 2), dtype=int))
    touch(key, len(peaks), touches)
    results = {"touch": touches}
    for shift in (0, 35):
        tags = [c.label(db, i, t, meta, shift=shift) for i, t in peaks]
        for name in ("all", "isolated"):
            counts = Counter()
            halves = {k: [[], []] for k in ("long", "short")}
            for (i, t), k, ok in zip(peaks, tags, mask):
                if name == "isolated" and not ok:
                    continue
                counts[k] += 1
                if abs(t-mid) < 1 or k not in (1, 2):
                    continue
                for size, fn in (("long", c.spectrum), ("short", brief)):
                    if (i, size) not in signals:
                        signals[i, size] = fn(y, i), fn(y, i-5921)
                    halves[size][int(t >= mid)].append((i, k, db[i], *signals[i, size]))
            pairs, long = c.score(halves["long"], 6)
            other, short = c.score(halves["short"], 6)
            assert pairs == other and bool(long) == bool(short) and long[1:2] == short[1:2]
            nums = tuple(counts[k] for k in (1, 2, 3, 0)) + pairs
            scores = (long[0], short[0], long[1], long[2], short[2]) if long else ()
            print(key, name, shift, *nums, *(scores or ["unsupported"]))
            results[name, shift] = nums, scores
    return results


def report(panel, records):
    print(panel, len(records), "encounters")
    touch(panel, sum(sum(r["all", 0][0][:4]) for r in records), sum(r["touch"] for r in records))
    for name in ("all", "isolated"):
        for shift in (0, 35):
            rows = [r[name, shift] for r in records]
            totals = tuple(map(sum, zip(*(n for n, _ in rows))))
            used = [s for _, s in rows if s]
            print(name, shift, *totals, "supported", len(used))
            if not used:
                if (panel, name, shift) == ("remaining", "all", 0):
                    print("remaining short all INCONCLUSIVE")
                continue
            long, short, level, old_long, old_short = zip(*used)
            print("mean long short level prior-long prior-short", c.show(map(mean, zip(*used))))
            if shift:
                continue
            for label, values in (("long", long), ("short", short),
                                  ("short-minus-long", [b-a for a, b in zip(long, short)])):
                lo, hi = c.bootstrap(values)
                omitted = c.omissions(values) if len(values) > 1 else ()
                print(label, "mean interval omitted", c.show([mean(values), lo, hi, *omitted]))
            if panel == "remaining" and name == "all":
                ok = (len(short) >= 12 and mean(short) >= F(65, 100)
                      and c.bootstrap(short)[0] > .5 and min(c.omissions(short)) > F(1, 2)
                      and mean(short) > max(mean(level), mean(old_short)))
                print("remaining short all", "PASS" if ok else "FAIL"
                      if len(short) >= 12 and mean(short) <= F(1, 2) else "INCONCLUSIVE")


def sanity():
    c.sanity()
    assert HANN.shape == (395,) and HANN[197] == 1 and HANN[0] == HANN[-1] == 0
    assert not brief(np.zeros(1000), 500).any()
    y = np.arange(1000, dtype=float)
    original = brief(y, 500)
    y[698:] *= 100
    assert np.array_equal(original, brief(y, 500))
    picks = [(x, F(x, c.RATE)) for x in (100, 3000, 4974, 6947, 8921, c.RATE-100)]
    assert isolated(picks, 0, 1) == [False, True, False, False, True, False]
    m = dict(a=0, b=0, va="0", vb="0", ya="30", yb="71.1")
    z = list(overlap(0, F(), m))
    assert z[0] == (0, 1) and z[5] == (1, 1) and z[7] == (0, 0)


def main(args):
    if not __debug__ or len(args) != 4:
        raise SystemExit("Run with assertions and four cache directories")
    from remaining_check import verify as verify_remaining
    sanity()
    first, older, low_a, low_b = map(Path, args)
    original = verify(first, older)
    newer = verify_remaining(low_a, low_b)
    caches = (original["first"], original["older"], newer["first"], newer["older"])
    print("mask id original isolated sha256")
    print("touch id peaks moved-C/C moved-C/S moved-S/C moved-S/S long/C long/S short/C short/S")
    print("Each entry counts peaks with shared indices,shared energy samples. C central, S side.")
    print("id selection shift-ms A B both neither earlyA earlyB pairs lateA lateB pairs",
          "long short level prior-long prior-short")
    panels = {}
    for label, (root, items), n in zip(("first", "older", "lowA", "lowB"), caches, (12,12,9,7)):
        assert len(items) == n
        panels[label] = [audit(root, m, label) for m in items]
    for label, records in panels.items():
        report(label, records)
    report("remaining", panels["lowA"] + panels["lowB"])


if __name__ == "__main__":
    main(sys.argv[1:])
