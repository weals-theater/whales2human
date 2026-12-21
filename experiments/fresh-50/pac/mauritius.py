"""Two reciprocal timing comparisons on digitized plots of one pair."""
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import argparse
import csv
import math

import numpy as np


def require(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(path)



def flips(a, b):
    gap = abs(a[:, None]-b)
    i, j = np.where((gap >= .02) & (gap <= .08))
    seen_a, seen_b, matched = set(), set(), []
    for k in np.argsort(gap[i, j], kind="stable"):
        left, right = i[k], j[k]
        if left in seen_a or right in seen_b:
            continue
        x, y = a[left], b[right]
        seen_a.add(left)
        seen_b.add(right)
        matched.append(((x+y)/2, x < y))
    matched.sort()
    v = [first != next_ for (t, first), (u, next_) in zip(matched, matched[1:]) if u-t <= .6]
    return np.mean(v) if v else np.nan, len(v)


def quiet(a, b):
    gaps = np.diff(np.sort(np.r_[a, b]))
    bridge = 2+min(a.min(), b.min())-max(a.max(), b.max())
    return np.array([max(bridge, max(gaps)), max(gaps)])


def test(tracks, start, end, shifts, jitter, rng, recount):
    a, b = [np.sort(x+rng.uniform(-jitter, jitter, len(x))) for x in tracks]
    a, b = [x[(x >= start) & (x < end)] for x in (a, b)]
    baseline, n = flips(a, b)
    sims = [flips(start+(a-start+r)%(end-start), b)[0] for r in shifts[:, 0]*(end-start)]
    summary = []
    for k, t in enumerate(range(start, end-1, 2)):
        left, right = [x[(x >= t) & (x < t+2)]-t for x in (a, b)]
        if min(len(left), len(right)) < 3:
            continue
        shared = np.broadcast_to(right, (len(shifts), len(right)))
        ordered = np.sort(np.column_stack(((left+2*shifts[:, [k+1]]) % 2, shared)), axis=1)
        linear = np.diff(ordered, axis=1).max(axis=1)
        loop = np.maximum(linear, 2+ordered[:, 0]-ordered[:, -1])
        summary.append(np.vstack((quiet(left, right), np.column_stack([loop, linear]))))
    quiets = np.mean(summary, axis=0)
    if recount:
        print("n flip, windows", n, len(summary))
    return np.column_stack(([baseline, *sims], quiets))


def mauritius(pdf, script):
    require(script, "1ac1a5b477c97d7b55a632552b7ba6fb1fd7c7594435d05fbf26f64582d459c5")
    require(pdf, "7488d49345b84da6364e8e38933ccd4db3ac206b452c4ff6d4b494ed068e38aa")
    spec = spec_from_file_location("sparring_level", script)
    source = module_from_spec(spec)
    spec.loader.exec_module(source)
    scenes = source.read(pdf, False)
    rng = np.random.default_rng(34025)
    center, perturbed = [], []
    for scene, panels in sorted(scenes.items()):
        _, _, (x0, start), (x1, end), _ = source.PLOTS[scene]
        dt = (end-start)/(x1-x0)
        tracks = [start+(x-x0)*dt for x, level in panels.values()]
        shifts = rng.random((999, 1+(end-start)//2))
        obs = test(tracks, start, end, shifts, 0, rng, True)
        print(scene, "flip, circle and linear quiet", obs[0], "shifted", np.nanmean(obs[1:], axis=0))
        center.append(obs)
        # Repeatedly re-fit pairs after perturbing observations. Each
        # replicate compares against 31 shifts on the perturbed tracks.
        local = []
        for _ in range(199):
            z = test(tracks, start, end, rng.random((31, shifts.shape[1])), .5*dt, rng, False)
            local.append(z[0]-np.nanmean(z[1:], axis=0))
        perturbed.append(local)
    center = np.asarray(center)
    keep = np.isfinite(center).all(axis=(0, 2))
    means = center[:, keep].mean(axis=0)
    obs, reference = means[0], means[1:]
    print("means", obs, "null", reference.mean(axis=0), "effects", obs-reference.mean(axis=0))
    good = (reference-obs)*np.array([1, -1, -1]) >= -1e-12
    print("as good", good.sum(axis=0), "out of", len(reference))
    print("relative reductions", 1-obs[1:]/reference[:, 1:].mean(axis=0))
    print("jittered effect percentiles", np.quantile(np.nanmean(perturbed, axis=0), [.025, .5, .975], axis=0))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("script", type=Path)
    args = p.parse_args()
    mauritius(args.pdf, args.script)
