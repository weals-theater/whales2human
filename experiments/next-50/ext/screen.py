"""Frozen directions, exploratory controls. Pass the directory of the three inputs."""
from collections import Counter, defaultdict
from bisect import bisect_left, bisect_right
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from support import paired, tables, complete, minutes, old, new, split, rates, valid


def fit(train, test):
    x, y = train[:, 3:], train[:, 0]
    scale = x.std(axis=0)
    scale[scale == 0] = 1
    mu = x.mean(axis=0)
    z = (x-mu)/scale
    b = np.linalg.solve(z.T@z+10*np.eye(z.shape[1]), z.T@(y-y.mean()))
    return y.mean()+((test[:, 3:]-mu)/scale)@b


def score(label, groups, delta, cross=False, absolute=False):
    print(label, 'rows cue, baseline, update, blanket, alternative, gain')
    summary = []
    for key in sorted(groups):
        if not cross and key == '199':
            print(key, 'fit', len(groups[key]))
            continue
        test = np.asarray(groups[key], float)
        train = np.asarray([v for group in groups if group != key and (cross or group == '199')
                            for v in groups[group]], float)
        assert np.isfinite(train).all() and np.isfinite(test).all()
        y, mark, alt = test[:, :3].T
        raw = fit(train, test)
        if label == 'stroke-yield':
            base = np.maximum(raw, 0)
            bonus = delta*base
        else:
            base = np.clip(raw, 0, 1)
            bonus = delta
        def loss(x):
            pred = base+bonus*x
            if label != 'stroke-yield':
                pred = np.clip(pred, 0, 1)
            return np.mean(abs(pred-y) if absolute else (pred-y)**2)
        panel = [loss(0), loss(mark), loss(1), loss(alt), loss(0)-loss(mark)]
        print(key, len(mark), int(mark.sum()), *np.round(panel, 8))
        summary.append(panel)
    if cross:
        a = np.asarray(summary)
        print('equal pairs', *np.round(a.mean(axis=0), 8), 'wins', int(sum(a[:, -1] > 0)),
              'mean relative saving', round(float(np.mean(a[:, -1]/a[:, 0])), 8))


def weight(bins):
    first, last = split(rates(bins))
    return first.sum()/(first.sum()+last.sum())


def lead(rows, latest):
    def peak(r):
        return np.flatnonzero(r == r.max())[-1 if latest else 0]
    u = peak(rates(rows))
    v = peak(abs(np.diff(rates(rows, 'depth'))))+1
    return u < v, u/(len(rows)-1)


def erosion(rows, shift):
    x = rates(rows)
    k = (len(x)-shift)//2
    return 1-x[shift:shift+2*k].reshape(-1, 2).mean(axis=1).max()/x.max()


def rise(x, key):
    z = rates(x, key)
    return np.median(z[-2:])-np.median(z[-4:-2])


def buzz(data):
    nxt, prev = {}, {}
    for events in data.values():
        for x, y in zip(events, events[1:]):
            nxt[x[2]['']] = y
            if x[1] <= y[0]:
                prev[y[2]['']] = x
    groups = defaultdict(lambda: defaultdict(list))
    for k, (_, _, key, a, x), hist in paired(data):
        q = hist[0][2]
        b, z = hist[1][2:]
        y, target = nxt[b['']][2:]
        def add(name, value, signal, extra, other=0):
            if valid(a, 'duration', 'depth_mean') and valid(b, 'depth_mean'):
                groups[name][k].append([value, signal, other, float(a['duration']),
                                         float(a['depth_mean']), float(b['depth_mean']), *extra])
        if all(complete(v, 'clickrate') and rates(v).max() > 0 for v in [x, z, target]):
            past = prev[key][3] if key in prev else []
            if complete(past, 'clickrate') and rates(past).max() > 0:
                add('half-load', weight(target), weight(x) > .5, [weight(z)], weight(past) > .5)
            if all(complete(v, 'depth') for v in (x, z, target)):
                for j in [0, 1]:
                    flag, time = lead(x, j)
                    add('pace-lead'+('-last' if j else ''), lead(target, j)[0], flag,
                        [time, lead(z, j)[0]])
            for j in [0, 1]:
                r = rates(x)
                add('peak-erosion'+('-shift' if j else ''), erosion(target, j),
                    np.sum(r == r.max()) == 1, [erosion(z, j), r.max()])
            if all(complete(v, 'ppeak.max') for v in (x, z, target)):
                add('rebound-db', rise(target, 'ppeak.max') >= 1, rise(x, 'ppeak.max') >= 1,
                    [rise(z, 'ppeak.max'), rise(x, 'clickrate')])
        if all(valid(v, 'repChange', 'rMax', 'duration') and float(v['duration']) > 0
               for v in [a, b, q, y]):
            def density(r):
                return float(r['repChange'])/float(r['duration'])
            add('peak-density', density(y) > .2, density(a) > .2,
                [density(b), density(q), float(a['rMax'])], float(a['repChange']) >= 2)
    for key, rows in groups.items():
        delta = .03 if key == 'half-load' else .02 if key.startswith('peak-erosion') else .05
        score(key, rows, delta, absolute=(delta < .05))


def dual(m):
    for tag in ('248', '250'):
        a, b = (m['sw19_'+tag+j] for j in 'ab')
        lo, hi = max(a[0, 0], b[0, 0]), min(a[-1, 0], b[-1, 0])+60
        for shift, nearest in [(0, False), (300, False), (0, True)]:
            ratios = []
            counts = Counter()
            for t in np.arange(lo+shift, hi-600+1, 600):
                i = bisect_left(a[:, 0], t)
                j = abs(b[:, 0]-a[i, 0]).argmin() if nearest else bisect_left(b[:, 0], t)
                x, y = a[i:i+10, 4], b[j:j+10, 4]
                if min(len(x), len(y)) < 10 or not np.isfinite([x, y]).all():
                    counts['edge or missing'] += 1
                    continue
                if sum(abs(x-y)) == 0:
                    counts['identical'] += 1
                    continue
                ratios.append(abs(sum(x-y))/sum(abs(x-y)))
            print('stroke-pool', tag, shift, nearest, len(ratios), np.median(ratios), dict(counts))
        differences = []
        for t in np.arange(lo+60, hi-1800+1, 1800):
            values = []
            for stream in (a, b):
                inside = (stream[:, 0] > t) & (stream[:, 0] < t+1800)
                grid = np.r_[t, stream[inside, 0], t+1800]
                depth = np.interp(grid, stream[:, 0], stream[:, 1], left=np.nan, right=np.nan)
                simple = stream[(stream[:, 0] >= t) & (stream[:, 0] < t+1800), 1]
                assert len(simple) == 30
                values.append([np.sum((depth[:-1]+depth[1:])*np.diff(grid))/3600, simple.mean()])
            differences.append(np.subtract(*values))
        for col, n in [(0, 6), (1, 6), (0, 3)]:
            errors = np.array(differences)[:, col]
            assert np.isfinite(errors).all()
            e = abs(errors[n:]-np.median(errors[:n]))
            print('pressure-sum', tag, 'simple', col, 'fit', n, 'within/total, median, worst',
                  int(sum(e <= 1)), len(e), *np.round([np.median(e), max(e)], 7))


def minute_pairs(m):
    groups = defaultdict(lambda: defaultdict(list))
    zeros = Counter()
    for pair in ('241a 241b', '244a 245a', '255b 255c', '259a 259b'):
        group = pair[:3]
        for one, two in (pair.split(), pair.split()[::-1]):
            a, b = m['sw19_'+one], m['sw19_'+two]
            for i in range(5, len(b)):
                t = b[i, 0]
                j = bisect_right(a[:, 0], t)-1
                if j < 5 or t-a[j, 0] >= 60:
                    continue
                x, y = a[j-5:j+1], b[i-5:i+1]
                if not all((np.isfinite(z[:-1]).all() and np.isfinite(z[-1, 1]) and
                            np.all(z[:, 2] == 1)) for z in [x, y]):
                    continue
                if min(x[-1, 1], y[-1, 1]) < 100:
                    continue
                mark = x[-3, 3] > 0
                old_mark = x[-5, 3] > 0
                delta = x[:, 1]-y[:, 1]
                steps = np.diff(y[:, 1])
                z = [y[-1, 1], *steps[-2:], *y[-3:-1, 4], *y[-3:-1, 3]]
                def add(key, outcome, features):
                    groups[key][group].append([outcome, mark, old_mark, *z, *features])
                def full(a, j, steps):
                    v = a[j:j+steps+1]
                    return (len(v) == steps+1 and np.isfinite(v[:, 1]).all()
                            and np.all(v[:, 2] == 1))
                if full(b, i, 3):
                    if 20 <= abs(delta[-1]) <= 200 and full(a, j, 3):
                        change = a[j+3, 1]-b[i+3, 1]
                        add('depth-swap', change*delta[-1] < 0,
                            [*delta[-3:], *abs(delta[-3:]), *np.diff(x[-3:, 1])])
                    if np.any(y[-5:-1, 3] > 0):
                        indices = np.flatnonzero(y[-5:-1, 3] > 0)
                        layers = y[-5:-1, 1][indices]
                        lo, hi = min(layers)-25, max(layers)+25
                        add('last-layer', not lo <= b[i+3, 1] <= hi,
                            [y[-1, 1]-lo, hi-y[-1, 1], max(0, lo-y[-1, 1], y[-1, 1]-hi),
                             4-indices[-1]])
                if full(b, i, 2) and np.isfinite(b[i:i+2, 4]).all():
                    strokes = b[i:i+2, 4]
                    travel = abs(np.diff(b[i:i+3, 1]))
                    if y[-2, 4] > 0 and steps[-1]*steps[-2] > 0:
                        if sum(strokes) <= 0:
                            zeros[group] += 1
                        else:
                            add('stroke-yield', travel.sum()/strokes.sum(),
                                [*abs(steps[-2:]), sum(abs(steps[-2:]))/y[-3:-1, 4].sum()])
                    if y[-2, 4] != y[-3, 4]:
                        concord = (strokes[1]-strokes[0])*(travel[1]-travel[0])
                        past = (y[-2, 4]-y[-3, 4])*(abs(steps[-1])-abs(steps[-2]))
                        add('stroke-link', .5+.5*np.sign(concord), [np.sign(past), *abs(steps[-2:])])
    print('stroke-yield zeros', dict(zeros))
    for key, rows in groups.items():
        score(key, rows, -.05 if key in ('stroke-yield', 'last-layer') else .05,
              cross=True, absolute=(key == 'stroke-yield'))


def budget(data, m):
    results = defaultdict(list)
    counts = Counter()
    for tag, events in data.items():
        t = np.rint(1000*m[tag][:, 4]).astype(int)
        starts = np.array([x[0] for x in events])
        ends = np.array([x[1] for x in events])
        for k, edge in enumerate(t):
            n, dur, rc = m[tag][k, [3, 5, 6]]
            if n != 1 or not (dur > 0 and rc > 0):
                continue
            idx = np.flatnonzero((starts < edge+60000) & (ends > edge))
            if len(idx) != 1:
                counts['not isolated'] += 1
                continue
            j = idx[0]
            if starts[j] < edge or ends[j] > edge+60000:
                counts['crossing'] += 1
                continue
            if abs(dur*1000-(ends[j]-starts[j])) > 1000+1e-6 or rc+dur > 61+1e-9:
                counts['duration'] += 1
                continue
            side = max(starts[j]-edge, edge+60000-ends[j])/1000
            results[tag].append([rc > side+1+1e-9, rc > side+2+1e-9])
    a = np.vstack(list(results.values()))
    equal = np.vstack([np.mean(v, axis=0) for v in results.values()])
    print('split-budget', dict(counts), 'minutes, devices', len(a), len(results),
          'hits', a.sum(axis=0), 'pooled', a.mean(axis=0), 'equal', equal.mean(axis=0))


if __name__ == '__main__':
    data = tables()
    m = minutes(new, True)
    buzz(data)
    dual(m)
    minute_pairs(m)
    budget(data, minutes(old))
