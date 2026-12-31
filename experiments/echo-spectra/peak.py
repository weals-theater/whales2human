"""T-5220. Retest the taper at the anchor and screen out its neighbours."""
from pathlib import Path
import math
import random
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
base = runpy.run_path(str(HERE / "score.py"))
FS = base["FS"]
BINS = base["BINS"]
NAMES = ("long", "short", "isolated-long", "isolated-short")


def narrow(y, pos):
    window = y[pos[:, None] + np.arange(-197, 198)] * np.hanning(395)
    power = np.abs(np.fft.rfft(window, n=2048, axis=1)) ** 2
    bands = np.add.reduceat(power[:, :BINS[-1]], BINS[:-1], axis=1)
    features = np.log(np.maximum(bands, 1e-30))
    flat = np.ptp(features, axis=1) == 0
    features -= features.mean(axis=1, keepdims=True)
    features[flat] = 0.
    length = np.linalg.norm(features, axis=1)
    return features / np.where(length, length, 1.)[:, None]


def isolated(pos, t, start, end):
    use = (t >= start+.01) & (t < end-.01)
    ok = np.diff(pos) >= 1974
    use[1:] &= ok
    use[:-1] &= ok
    return use


def test():
    base["checks"]()
    assert not narrow(np.zeros(5000), np.array([2300])).any()
    assert np.hanning(395).argmax() == 197
    pos = np.array([0, 3000, 4973, 8000, 9974, 15000])
    assert isolated(pos, pos/FS, 0, .08).tolist() == [False, False, False, True, True, False]
    y = np.zeros(5000)
    y[3000+790] = 1.
    assert not narrow(y, np.array([3000])).any()


def one(root, item):
    info, x = base["load"](root, item)
    y, level, pos, t = base["locate"](x, info)
    del x
    db = level[pos]
    middle = (info.start+info.end)/2
    bits = base["mark"](level, pos, t, info)
    shifted = base["mark"](level, pos, t, info, offset=35)
    alone = isolated(pos, t, info.start, info.end)
    features = [(f(y, pos), f(y, pos-5921)) for f in (base["spectra"], narrow)]
    out = {}
    for screen, use in enumerate((np.ones(len(pos), dtype=bool), alone)):
        def halves(code):
            return tuple(base["matches"](code, t, db, use & side, 6)
                         for side in (t <= middle-1, t >= middle+1))
        early, late = halves(bits)
        fake = halves(shifted)
        for width, (now, before) in enumerate(features):
            name = NAMES[screen*2 + width]
            values = [base["vote"](feature, early, late) for feature in (now, db[:, None], before)]
            values.append(base["vote"](now, *fake))
            out[name] = values
            print(info.encounter, name, len(pos), int(sum(use)), *early[2], *late[2],
                  *fake[0][2], *fake[1][2], *(fmt(v) for v in values))
    return out


def fmt(v):
    return "-" if v is None else f"{float(v):.8f}"


def mean(x):
    return math.fsum(x)/len(x) if x else None


def limits(x):
    n = len(x)
    if n < 2:
        return [None]*4
    rng = random.Random(521819)
    sample = [math.fsum(x[rng.randrange(n)] for _ in range(n))/n for _ in range(20000)]
    loo = [(math.fsum(x)-v)/(n-1) for v in x]
    return [*np.quantile(sample, [.025, .975]), min(loo), max(loo)]


def summarize(title, data, primary=False):
    print(title, "eligible", len(data))
    print("variant n spectrum lo hi omit_min omit_max level earlier shifted_n shifted")
    for name in NAMES:
        lists = [[float(a) for a in col if a is not None]
                 for col in zip(*(r[name] for r in data))]
        scores, db, before, shift = lists
        ci = limits(scores)
        print(name, len(scores), fmt(mean(scores)), *map(fmt, ci),
              fmt(mean(db)), fmt(mean(before)), len(shift), fmt(mean(shift)))
        if name == "short" and primary:
            if len(scores) < 12:
                verdict = "INCONCLUSIVE: insufficient coverage"
            elif mean(scores) <= .5:
                verdict = "FAIL: sample direction"
            elif (mean(scores) >= .65 and ci[0] > .5 and ci[2] > .5
                  and mean(scores) > max(mean(db), mean(before))):
                verdict = "PASS: selected peaks only"
            else:
                verdict = "INCONCLUSIVE: score or control"
            print("remaining short", verdict)
    for prefix in ("", "isolated-"):
        diffs = [r[prefix+"short"][0]-r[prefix+"long"][0] for r in data
                 if None not in (r[prefix+"short"][0], r[prefix+"long"][0])]
        print(prefix+"short-minus-long", len(diffs), fmt(mean(diffs)),
              "omit", *map(fmt, limits(diffs)[2:]))


def main(first, older, low_a, low_b):
    test()
    retained = runpy.run_path(str(HERE / "check_ranges.py"))["verify"](first, older)
    rest = runpy.run_path(str(HERE / "remaining_check.py"))["verify"](low_a, low_b)
    print("id variant peaks kept earlyA earlyB pairs lateA lateB pairs",
          "decoyEarlyA decoyEarlyB pairs decoyLateA decoyLateB pairs",
          "spectrum level earlier shifted")
    both = []
    for label, group in (("original", retained), ("remaining", rest)):
        for series, (root, rows) in group.items():
            print(label, series)
            data = [one(root, r) for r in rows]
            summarize(label+"-"+series, data)
            if label == "remaining":
                both.extend(data)
    summarize("remaining-combined", both, True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main(*map(Path, sys.argv[1:]))
