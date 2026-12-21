"""Nine exploratory catalogue comparisons. Usage: catalogues.py S02.csv S03.csv"""
from itertools import permutations
from scipy.optimize import minimize
from scipy.special import expit

from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from pathlib import Path
import csv
import sys

import numpy as np


def read(path, pac):
    expected = ("96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf" if pac else
                "7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d")
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(path)
    keys = set()
    calls = []
    with path.open(encoding="utf-8-sig") as f:
        for line, r in enumerate(csv.DictReader(f), 2):
            try:
                d = date.fromisoformat(r["date"])
            except ValueError:
                continue
            key = (d, r["grpvar"], r["coda_number"]) if pac else (d, r["codanum"])
            if key in keys:
                raise ValueError(line)
            keys.add(key)
            n = min(30, int(r["nclicks"])-1) if pac else 25
            g = []
            for j in range(1, n+1):
                v = float(r[f"ICI{j}"] or "0")
                if not np.isfinite(v) or v <= 0:
                    break
                g.append(v)
            calls.append((d, np.asarray(g), r))
    return calls


def report(name, days, values, high=False):
    """The first two columns are the reference and proposed score."""
    matrix = np.asarray(values)
    groups = defaultdict(list)
    for i, d in enumerate(days):
        groups[d].append(i)
    a = np.array([matrix[ii].mean(axis=0) for d, ii in sorted(groups.items())])
    means = a.mean(axis=0)
    gain = (a[:, 1]-a[:, 0])*(1 if high else -1)
    n = len(gain)
    draws = np.random.default_rng(3300).choice(gain, size=(10000, n))
    left = (gain.sum()-gain)/(n-1)
    print(name, "n days", len(days), n, "averages", means, "gain", gain.mean(), "ratio",
          gain.mean()/means[0] if means[0] else "na", "CI", np.quantile(draws.mean(axis=1), [.025, .975]),
          "drop", min(left), max(left), "W/T/L", sum(gain>1e-12), sum(abs(gain)<=1e-12), sum(gain < -1e-12))
    return means


def nearvisit(pac):
    groups = defaultdict(lambda: defaultdict(list))
    for day, g, r in pac:
        a, c, label = r["loc"], r["clan_name"], r["coda_type"]
        if len(g) < 4 or c in ("", "#N/A") or label in ("", "#N/A") or not a:
            continue
        groups[a, c, label, r["nclicks"]][day].append(g[:4]/g[:4].sum())
    days, areas, scores = [], [], []
    for (a, c, label, n), records in groups.items():
        pool = [d for d, v in records.items() if len(v) >= 2]
        for d in sorted(pool):
            near = [v for v in pool if v.year == d.year and v < d]
            old = [v for v in pool if v.year < d.year]
            if not near or not old:
                continue
            days.append(d)
            areas.append(a)
            # Exact expected squared error for two independent size-two
            # draws without replacement, by adding finite-population variance.
            costs, sampled = [], []
            for b in [max(old), max(near)]:
                h, f = np.array(records[d]), np.array(records[b])
                cost = sum((h.mean(axis=0)-f.mean(axis=0))**2)
                v = sum(u.var(axis=0, ddof=1).sum()*(.5-1/len(u)) for u in (h, f))
                costs.append(cost)
                sampled.append(cost+v)
            scores.append(costs+sampled)
    days, scores, areas = map(np.asarray, [days, scores, areas])
    report("nearvisit previous-year current", days, scores[:, :2])
    report("nearvisit two", days, scores[:, 2:])
    report("nearvisit nonGAL", days[areas != "GAL"], scores[areas != "GAL", :2])


def scalefree(pac):
    selected = [(d, np.log(g), r["coda_type"]) for d, g, r in pac if len(g) == 4
                and int(r["nclicks"]) == 5 and r["coda_type"] not in ("", "#N/A")]
    a, labels = map(np.array, zip(*[(x, y) for d, x, y in selected if d.year < 2000]))
    mid = a-a.mean(axis=1, keepdims=True)
    mode = Counter(labels).most_common(1)[0][0]
    known = set(labels)
    days, correct = [], []
    unknown = 0
    for d, x, y in selected:
        if d.year < 2000:
            continue
        days.append(d)
        unknown += y not in known
        row = []
        for train, query in ((a, x), (mid, x-x.mean())):
            idx = np.argsort(np.sum((train-query)**2, axis=1), kind="stable")[:5]
            row.append(Counter(labels[idx]).most_common(1)[0][0] == y)
        correct.append(row+[mode == y])
    report("scalefree raw centered mode", days, correct, True)
    annual = defaultdict(lambda: defaultdict(list))
    for d, (a, b, _) in zip(days, correct):
        annual[d.year][d].append(int(b)-int(a))
    print("scalefree unknown", unknown, "years", {y: float(np.mean([np.mean(v) for v in u.values()]))
          for y, u in sorted(annual.items())})


def dayvoice(gal, cut):
    data = defaultdict(list)
    for d, g, r in gal:
        if r["autovpkcodastr"][:1] in ("a", "i"):
            data[d].append(int(r["autovpkcodastr"][0] == "a"))
    base = np.mean([np.mean(v) for d, v in data.items() if d < cut and len(v) >= 20])
    rng = np.random.default_rng(3307)
    panels = {}
    for d, v in sorted(data.items()):
        if d >= cut and len(v) >= 20:
            panels[d] = np.array([rng.choice(v, 20, replace=False) for _ in range(500)]).reshape(500, 2, 10).mean(axis=2)
    scores = []
    for d, v in panels.items():
        first, target = v.T
        ref = ((base-target)**2).mean()
        own = (((base+first)/2-target)**2).mean()
        other = np.mean([((base/2+u[:, 0]/2-target)**2).mean() for dt, u in panels.items() if dt != d])
        scores.append([ref, own, other])
    report("dayvoice prior own other", list(panels), scores)


def shuffled(name, days, groups, base, delta, y, square):
    # Reassign only the additional prediction within date and matching prefix.
    bygroup = defaultdict(list)
    for i, k in enumerate(zip(days, groups)):
        bygroup[k].append(i)
    count = Counter(days)
    rng = np.random.default_rng(3311)
    sim = np.zeros(999)
    observed = 0
    movable = 0
    for (d, group), idx in sorted(bygroup.items()):
        sims = rng.permuted(np.tile(delta[idx], (999, 1)), axis=1)
        if np.ptp(delta[idx]) > 1e-12:
            movable += len(idx)
        two = np.vstack((delta[idx], sims))
        errors = np.maximum(0, base[idx]+two)-y[idx]
        losses = (errors**2 if square else abs(errors)).sum(axis=1)/len(count)/count[d]
        observed += losses[0]
        sim += losses[1:]
    print(name, "movable, shuffle mean, as good or better", movable, sim.mean(), sum(sim <= observed+1e-12))


def bridgesound(gal, cut):
    train, test = defaultdict(Counter), []
    for d, g, r in gal:
        word = r["autovpkcodastr"][:5]
        if len(word) < 5 or set(word)-set("ai"):
            continue
        pair, y, full = word[1]+word[3], int(word[2] == "a"), word[:2]+word[3:]
        if d < cut:
            train[pair][y] += 1
            train[full][y] += 1
        else:
            test.append((d, pair, full, y))
    rows = []
    for d, pair, full, y in test:
        p = (train[pair][1]+1)/(train[pair].total()+2)
        z = (train[full][1]+8*p)/(train[full].total()+8)
        rows.append((p, z, y))
    p, z, y = np.array(rows).T
    days = np.array([x[0] for x in test])
    pairs = [x[1] for x in test]
    mask = np.array([s[0] != s[1] for s in pairs])
    costs = np.column_stack(((p-y)**2, (z-y)**2))
    report("bridgesound pair outer", days, costs)
    report("bridgesound opposed", days[mask], costs[mask])
    shuffled("bridgesound", days, pairs, p, z-p, y, True)


def codesettle(gal, cut):
    x, days, last, target = [], [], [], []
    for d, g, r in gal:
        word = r["autovpkcodastr"][:3]
        if len(g) < 4 or len(word) < 3 or set(word)-set("ai"):
            continue
        a, b, c, e = np.log(g[:4])
        x.append([1, a, b, abs(a-b), int(word[2] != word[1])])
        target.append(abs(e-c))
        days.append(d)
        last.append(word[2])
    x, target, days, last = map(np.asarray, (x, target, days, last))
    test = days >= cut
    y = target[test]
    b, c = [np.linalg.lstsq(x[~test, :k], target[~test], rcond=None)[0] for k in (4, 5)]
    p, z = np.maximum(0, x[test, :4] @ b), np.maximum(0, x[test] @ c)
    print("codesettle coefficient", c[-1])
    report("codesettle history switch", days[test], np.column_stack((abs(p-y), abs(z-y))))
    shuffled("codesettle", days[test], last[test], x[test, :4] @ c[:4], c[-1]*x[test, 4], y, False)


def outsideband(pac, gal):
    def features(calls):
        x = np.array([g[:4] for d, g, r in calls if len(g) >= 4])
        days = [d for d, g, r in calls if len(g) >= 4]
        a, b, c, future = x.T
        lo, hi = x[:, :3].min(axis=1), x[:, :3].max(axis=1)
        return (np.median(x[:, :3], axis=1), hi/lo, (b-a)*(c-b) > 0, (future < lo) | (future > hi), days)
    x, y, mono, t, days = features(pac)
    cutx, cuty = np.quantile(x, [.25, .5, .75]), np.quantile(y, [.25, .5, .75])

    def keys(v, w, h):
        return list(zip(np.searchsorted(cutx, v), np.searchsorted(cuty, w), h))

    freq = defaultdict(Counter)
    for (a, b, m), hit in zip(keys(x, y, mono), t):
        freq[a, b][hit] += 1
        freq[a, b, m][hit] += 1
    x, y, mono, t, days = features(gal)
    scores, uplift = [], []
    for (a, b, m), hit in zip(keys(x, y, mono), t):
        cell = freq[a, b]
        base = (cell[True]+1)/(cell.total()+2)

        def estimate(flag):
            f = freq[a, b, flag]
            return (f[True]+8*base)/(f.total()+8)

        uplift.append(estimate(True)-estimate(False))
        scores.append([(base-hit)**2, (estimate(m)-hit)**2, .25])
    report("outsideband width order constant", days, scores)
    print("outsideband predicted uplift", np.mean(uplift), "monotone test", mono.sum())


def zigzag(rows, label):
    days, gaps = zip(*[(d, g[:6]) for d, g, r in rows if len(g) >= 6])
    g = np.array(gaps)
    indexes = [(0, *a, 5) for a in permutations(range(1, 5))]
    for mode in ("raw", "rounded", "strong"):
        x = np.rint(g*1000) if mode == "rounded" else g
        ok = x.min(axis=1) > 0
        x = x[ok]
        v = x[:, indexes]
        middle = v[:, :, 1:-1]
        a, b = v[:, :, :-2]-middle, v[:, :, 2:]-middle
        peaks = a*b > 0
        if mode == "strong":
            peaks &= np.maximum(abs(a), abs(b)) >= .05*middle-1e-12
        n = peaks.sum(axis=2)
        report("zigzag "+label+" "+mode, np.asarray(days)[ok], np.column_stack((n.mean(axis=1), n[:, 0])), True)


def trimstart(pac, gal):
    def features(calls):
        z = np.array([g[:4] for d, g, r in calls if len(g) >= 4])
        d = [d for d, g, r in calls if len(g) >= 4]
        x = np.concatenate((z[:, :3], z[:, 1:]))
        return np.column_stack((np.log(x.sum(axis=1)), np.diff(np.log(x), axis=1))), d, np.repeat([1, 0], len(z))

    a, train, y = features(pac)
    b, days, t = features(gal)
    pred = []
    for j in (1, 3):
        mu, sd = a[:, :j].mean(axis=0), a[:, :j].std(axis=0)
        x = np.column_stack((np.ones(len(a)), (a[:, :j]-mu)/sd))
        test = np.column_stack((np.ones(len(b)), (b[:, :j]-mu)/sd))

        def objective(beta):
            s = x @ beta
            return (np.logaddexp(0, s)-s*y).mean(), x.T@(expit(s)-y)/len(x)

        fit = minimize(objective, np.zeros(j+1), jac=True, method="BFGS", options={"gtol": 1e-9})
        if np.linalg.norm(fit.jac) > 1e-7:
            raise ArithmeticError(fit.message)
        pred.append(((test @ fit.x >= 0) == t).astype(float))
    n = len(days)
    costs = np.array(pred).T
    report("trimstart duration plus", days, (costs[:n]+costs[n:])/2, True)
    take = np.arange(n)+n*np.random.default_rng(3312).integers(2, size=n)
    report("trimstart one", days, costs[take], True)


def tailclock(pac, gal):
    calls = [g for _, g, _ in pac if len(g) >= 3]
    x = np.log([g[:3] for g in calls])
    residuals = np.array([sum(g[3:]) for g in calls])
    lengths = np.array([len(g)-3 for g in calls])
    days, scores, continuation = [], [], []
    for d, g, _ in gal:
        if len(g) < 3:
            continue
        dist = np.sum((x-np.log(g[:3]))**2, axis=1)
        nearest = np.argsort(dist, kind="stable")[:32]
        times, counts = residuals[nearest], lengths[nearest]
        live = counts > 0
        estimate = np.median(counts)*np.median(times[live]/counts[live]) if any(live) else 0
        y = sum(g[3:])
        days.append(d)
        continuation.append(len(g) > 3)
        scores.append([abs(np.median(times)-y), abs(estimate-y), y])
    report("tailclock direct product zero", days, scores)
    report("tailclock continuing", np.array(days)[continuation], np.array(scores)[continuation])


if __name__ == "__main__":
    pac, gal = read(Path(sys.argv[1]), True), read(Path(sys.argv[2]), False)
    cut = sorted({d for d, _, _ in gal})[12]
    nearvisit(pac)
    scalefree(pac)
    dayvoice(gal, cut)
    bridgesound(gal, cut)
    codesettle(gal, cut)
    outsideband(pac, gal)
    zigzag(pac, "S02")
    zigzag(gal, "S03")
    trimstart(pac, gal)
    tailclock(pac, gal)
