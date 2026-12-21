"""S130. Compare four panels with fixed forecasts. Input PDF, sparring_level.py."""
from collections import Counter
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import sys
import numpy as np


def extract(pdf, code):
    if sha256(code.read_bytes()).hexdigest() != "1ac1a5b477c97d7b55a632552b7ba6fb1fd7c7594435d05fbf26f64582d459c5":
        raise ValueError(code)
    if sha256(pdf.read_bytes()).hexdigest() != "7488d49345b84da6364e8e38933ccd4db3ac206b452c4ff6d4b494ed068e38aa":
        raise ValueError(pdf)
    spec = spec_from_file_location("level", code)
    src = module_from_spec(spec)
    spec.loader.exec_module(src)
    panels = src.read(pdf, False)
    bottom = src.read(pdf, True)
    for n, panel in sorted(panels.items()):
        _, _, (x0, t0), (x1, t1), _ = src.PLOTS[n]
        dt = (t1-t0)/(x1-x0)
        tracks = {}
        for who, (x, lev) in panel.items():
            assert np.array_equal(x, bottom[n][who][0])
            u = np.column_stack([lev, bottom[n][who][1]])
            swings = np.full((len(u), 2), np.nan)
            for i in range(5, len(u)):
                swings[i] = np.median(u[i-2:i+1], axis=0)-np.median(u[i-5:i-2], axis=0)
            tracks[who] = (t0+(x-x0)*dt, swings)
        yield n, tracks, dt, t0, t1


def one_direction(a, b, levels, t0, t1, rng, primary):
    i = np.searchsorted(a, b-.1, side="right")-1
    j = np.arange(len(b))
    own = np.diff(b)
    other = np.diff(a)
    valid = lambda x: np.all((x >= .05) & (x <= .60), axis=1)
    ownok = np.r_[[False]*3, valid(np.lib.stride_tricks.sliding_window_view(own, 3))]
    aok = np.r_[[False]*3, valid(np.lib.stride_tricks.sliding_window_view(other, 3))]
    use = (b >= t0) & (b < t1) & (i >= 3) & ownok & aok[i] & (b-a[i] <= .6)
    hits = j[use & (j+3 < len(b))]
    hits = hits[b[hits+3] <= t1]
    prior = np.ptp(np.log(own[hits[:, None]+[-3, -2, -1]]), axis=1)
    target = np.ptp(np.log(own[hits[:, None]+[0, 1, 2]]), axis=1)
    cue = np.ptp(np.log(other[i[hits, None]+[-3, -2, -1]]), axis=1)
    spread = [abs(prior-target).mean(), abs(.75*prior+.25*cue-target).mean()]
    if primary:
        index = (np.arange(len(hits))[None, :]+rng.integers(len(hits), size=(999, 1))) % len(hits)
        shift = np.mean(abs((.75*prior-target)[None, :]+.25*cue[index]), axis=1)
    else:
        shift = None
    loud = []
    for side in (0, 1):
        keep = j[use & np.isfinite(levels[i, side]) & (j+1 < len(b))]
        keep = keep[b[keep+1] <= t1]
        rises = levels[i[keep], side] >= 1
        med = np.median(own[keep[:, None]+[-3, -2, -1]], axis=1)
        loud.extend([abs(med*(1+k*rises)-own[keep]).mean()*1000 for k in (0, -.1, .1)])
        if side == 0:
            counts = [len(hits), len(keep), sum(rises)]
    return counts, np.array(spread+loud), shift


def interleave(a, b):
    # Expected transition count in the presence of tied cross-track marks.
    labels = np.repeat([0, 1], [len(a), len(b)])
    pooled = np.r_[a, b]
    ix = np.argsort(pooled)
    same = abs(np.diff(pooled[ix])) < 1e-10
    marginal = labels[ix].astype(float)
    marginal[np.flatnonzero(same)] = .5
    marginal[np.flatnonzero(same)+1] = .5
    p, q = marginal[:-1], marginal[1:]
    return np.where(same, 1, p+q-2*p*q).mean()


def weave(a, b, t0, t1, rng, draws):
    scores, null = [], []
    for t in range(t0, t1):
        aa = a[(a >= t) & (a < t+1)]-t
        bb = b[(b >= t) & (b < t+1)]-t
        if min(len(aa), len(bb)) < 2:
            continue
        scores.append(interleave(aa, bb))
        values = np.column_stack(((aa+rng.random((draws, 1))) % 1, np.tile(bb, (draws, 1))))
        sequence = np.argsort(values, axis=1) < len(aa)
        null.append(np.mean(sequence[:, 1:] != sequence[:, :-1], axis=1))
    return len(scores), np.mean(scores), np.mean(null, axis=0)


def run(panels, rng, primary):
    averages, swaps, weave_null = [], [], []
    for n, tracks, dt, t0, t1 in panels:
        (a, av), (b, bv) = [tracks[k] for k in ("Ali", "Daren")]
        if not primary:
            a = a+rng.uniform(-dt/2, dt/2, len(a))
            b = b+rng.uniform(-dt/2, dt/2, len(b))
        arms = [one_direction(a, b, av, t0, t1, rng, primary),
                one_direction(b, a, bv, t0, t1, rng, primary)]
        blocks, obs, null = weave(a, b, t0, t1, rng, 999 if primary else 99)
        avg = np.mean([r[1] for r in arms], axis=0)
        averages.append(np.r_[avg, obs, null.mean()])
        if primary:
            print(n, "coverage", np.sum([r[0] for r in arms], axis=0), blocks, "values", averages[-1])
            swaps.extend([r[2] for r in arms])
            weave_null.append(null)
    allrows = np.array(averages)
    if primary:
        mean = allrows.mean(axis=0)
        phase = np.mean(weave_null, axis=0)
        swap = np.mean(swaps, axis=0)
        print("means own, spread, upper base/cue/reverse, lower base/cue/reverse, weave/null", mean)
        print("spread rotated mean and as good", swap.mean(), sum(swap <= mean[1]+1e-12))
        print("weave as good", sum(phase >= mean[8]-1e-12))
    return allrows[:, [0, 2, 5, 8]]-allrows[:, [1, 3, 6, 9]]


if __name__ == "__main__":
    panels = list(extract(*map(Path, sys.argv[1:3])))
    rng = np.random.default_rng(3301)
    gains = run(panels, rng, True)
    print("gain", gains.mean(axis=0))
    trials = np.array([run(panels, rng, False) for _ in range(250)])
    print("timing overall 95%", np.quantile(trials.mean(axis=1), [.025, .975], axis=0))
    for i, panel in enumerate(panels):
        print("timing", panel[0], "95%", np.quantile(trials[:, i], [.025, .975], axis=0))
