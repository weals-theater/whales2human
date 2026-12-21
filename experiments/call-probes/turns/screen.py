"""Test whether interior timing deviations carry between annotated roles.

Selection adapted from experiments/forecast-probes/passages/screen.py.
"""

import csv
from collections import Counter, defaultdict
from datetime import date
from fractions import Fraction
from hashlib import sha256
from itertools import product, accumulate
from math import log, sqrt
from statistics import median
from pathlib import Path
import sys

import numpy as np
from typing import NamedTuple


SEC = 10_000_000
SHA = "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"


class Call(NamedTuple):
    row: int
    rec: str
    start: int
    gaps: tuple
    identity: int
    focal: bool
    other: bool

    @property
    def known(self):
        return self.focal and self.identity != 9999

    @property
    def end(self):
        return self.start + sum(self.gaps)


def read(root):
    path = Path(root) / "S19A" / "retag.csv"
    if sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Check S19A input version")
    days = defaultdict(lambda: defaultdict(list))
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row, r in enumerate(csv.DictReader(f), 2):
            d, m, y = r["Date"].replace("מרץ", "03").replace("מאי", "05").split("-")
            day = date(int(y), int(m), int(d))
            tag = r["Tag"]
            if int(tag[2:5]) != day.timetuple().tm_yday:
                raise ValueError(f"Inconsistent date on S19A row {row}")
            n = int(r["nClicks"])
            gaps = tuple(round(float(r[f"ICI{i}"] or 0)*SEC) for i in range(1, min(n, 41)))
            if not 3 <= n <= 41 or min(gaps) <= 0:
                gaps = ()
            identity = int(r["IDN"])
            focal = r["Whale"] == "1" and r["Focal"] == "1.0" and identity > 0
            other = r["Whale"] == "2" and r["Focal"] == "0.0" and identity == 0
            call = Call(row, r["REC"], round(float(r["TsTo"])*SEC), gaps,
                        identity, focal, other)
            days[day.isoformat()][tag].append(call)
    return days


def select(tags):
    # Rank by known wearer calls with 3+ marks, without an IPI gate.
    def rank(tag):
        return sum(c.known and bool(c.gaps) and "_" in c.rec for c in tags[tag])
    return max(sorted(tags), key=rank)


def triples(tags):
    chosen = select(tags)
    # As in T-850 a competing same-date focal credit vetoes the row
    # even if the other tag's recording key lacks a usable suffix.
    local = [x for x in tags[chosen] if x.focal and x.gaps]
    others = [x for tag in tags if tag != chosen for x in tags[tag] if x.focal and x.gaps]
    veto = {x.row for x, y in product(local, others)
            if len(x.gaps) == len(y.gaps) and
            all(abs(u-v) < SEC//500 for u, v in zip(x.gaps, y.gaps))}
    groups = defaultdict(list)
    for c in tags[chosen]:
        if "_" in c.rec:
            groups[c.rec].append(c)
    kept = []
    for calls in groups.values():
        # Retain unknown and invalid rows in the sequence so removal
        # cannot manufacture consecutive starts.
        calls.sort(key=lambda c: (c.start, c.row))
        counts = Counter(c.start for c in calls)
        for p, a, b in zip(calls, calls[1:], calls[2:]):
            if not (p.known and a.other and b.known and p.identity == b.identity):
                continue
            if any(c.row in veto or counts[c.start] != 1 or len(c.gaps) < 2
                   or min(c.gaps[:2]) < SEC//100 for c in (p, a, b)):
                continue
            if p.end >= a.start or b.start-a.end < SEC//20:
                continue
            if max(a.start-p.start, b.start-a.start) > 30*SEC:
                continue
            kept.append((p, a, b))
    return sorted(kept, key=lambda t: (t[2].start, t[2].rec, t[2].row))


def ratio(x, y):
    return Fraction(x, y) if y else Fraction(0)


def features(g):
    """Each integer error divided by nD gives its fractional displacement."""
    n, d = len(g), sum(g)
    edges = range(1, n)
    e = [n*t-i*d for i, t in zip(edges, accumulate(g[:-1]), strict=True)]
    w = [abs(v) for v in e]
    m, scale = n-1, n*d
    energy = sum(v*v for v in e)
    left = sum(v*(2 if 2*i < n else 1) for i, v in zip(edges, e) if 2*i <= n)
    right = sum(v*(2 if 2*i > n else 1) for i, v in zip(edges, e) if 2*i >= n)
    return (
        ratio(e.index(min(e))+1, n),
        sqrt(ratio(energy, m*scale**2)),
        ratio(sum(x*y < 0 for x, y in zip(e, e[1:])), m-1),
        ratio(sum(v*v for v in e if v > 0), energy),
        ratio(sum(abs(2*i-n)*v for i, v in zip(edges, w)), 2*n*sum(w)),
        ratio(abs(left-right), m*scale),
        ratio(sum(2*v > d for v in w), m),
        int(min(e) < 0 < max(e)),
        -ratio(sum(abs(x+y) for x, y in zip(e, e[::-1])), m*scale),
        ratio(max(w), sum(w)),
        ratio(max(w)-w[-1], scale),
        ratio(sum(v > 0 for v in e), m),
    )


def fractions(g):
    """Reconstruct each position on the unit interval without integer residuals."""
    n = len(g)
    u = [Fraction(i, n) for i in range(1, n)]
    r = [Fraction(sum(g[:i]), sum(g))-v for i, v in enumerate(u, 1)]
    a = list(map(abs, r))
    half = Fraction(1, 2)

    def mean(values):
        return sum(values)/len(values)

    def side(sign):
        weights = [1 if sign*(v-half) > 0 else half if v == half else 0 for v in u]
        return sum(x*y for x, y in zip(weights, r))/sum(weights)

    return (
        min(zip(r, u))[1],
        sqrt(mean([v**2 for v in r])),
        Fraction(sum((x < 0 < y or y < 0 < x) for x, y in zip(r, r[1:])), n-2) if n > 2 else 0,
        sum(max(v, 0)**2 for v in r)/sum(v**2 for v in r) if any(r) else 0,
        sum(abs(t-half)*v for t, v in zip(u, a))/sum(a) if any(a) else 0,
        abs(side(-1)-side(1)),
        Fraction(sum(v > Fraction(1, 2*n) for v in a), n-1),
        any(v > 0 for v in r) and any(v < 0 for v in r),
        -mean([abs(v+r[-i-1]) for i, v in enumerate(r)]),
        max(a)/sum(a) if any(a) else 0,
        max(a)-a[-1],
        Fraction(sum(v > 0 for v in r), n-1),
    )


def history(p, a):
    values = []
    for g in (p.gaps, a.gaps):
        values.append(log(len(g)))
        values.extend(log(v/SEC) for v in (sum(g), g[0], g[-1], median(g)))
    return values+[log((a.start-p.start)/SEC)]


def fit(x, y, train, test):
    mu, sd = x[train].mean(0), x[train].std(0)
    sd[sd < 1e-12] = 1
    z = (x[train]-mu)/sd
    intercept = y[train].mean()
    b = np.linalg.solve(z.T@z + 10*np.eye(len(sd)), z.T@(y[train]-intercept))
    pred = intercept + ((test-mu)/sd)@b

    # Original units, explicit unpenalized intercept, augmented QR.
    design = np.c_[np.ones(len(z)), x[train]]
    penalty = np.diag(np.r_[0, np.sqrt(10)*sd])
    q, r = np.linalg.qr(np.vstack((design, penalty)), mode='reduced')
    beta = np.linalg.solve(r, q.T@np.r_[y[train], np.zeros(len(penalty))])
    np.testing.assert_allclose(np.c_[np.ones(len(test)), test]@beta, pred, rtol=0, atol=1e-9)
    np.testing.assert_allclose(beta[1:]*sd, b, rtol=0, atol=1e-9)
    return pred, b[-1]


def score(key, k, cases, stats):
    days = np.array([d for d, _ in cases])
    cues = [stats[a][k] for _, (_, a, _) in cases]
    x = np.array([history(p, a)+[stats[p][k]] for _, (p, a, _) in cases], float)
    full = np.c_[x, np.asarray(cues, float)]
    y = np.array([stats[b][k] for _, (_, _, b) in cases], float)
    binary = key == 'inside-both'
    varying, changed = 0, 0
    scores, misses = [], []
    for day in sorted(set(days)):
        test = days == day
        rows = np.flatnonzero(test)
        n = len(rows)
        varying += int(len({cues[i] for i in rows}) > 1)
        history_pred, _ = fit(x, y, ~test, x[test])
        extended = np.repeat(full[test], n, axis=0)
        for j, i in enumerate(rows):
            replacements = [cues[v] for v in rows if i != v]
            extended[j*n+1:(j+1)*n, -1] = replacements
            changed += int(any(v != cues[i] for v in replacements))
        preds, slope = fit(full, y, ~test, extended)
        constant = y[~test].mean() if binary else np.median(y[~test])

        def loss(pred):
            if binary:
                return (np.clip(pred, 0, 1)-y[test])**2
            return abs(pred-y[test])

        actual, *alt = loss(preds.reshape(n, n).T)
        losses = np.column_stack([loss(history_pred), actual, np.mean(alt, axis=0), loss(constant)])
        scores.append([*losses.mean(axis=0), slope])
        print(key, day, n, *scores[-1], file=sys.stderr)
        for i, values in zip(rows, losses):
            misses.append((values[1]-values[0], day, tuple(c.row for c in cases[i][1]),
                           y[i], *values))
    print('miss', key, *max(misses), file=sys.stderr)
    array = np.asarray(scores)
    base, added, donor, fixed, slope = array.mean(axis=0)
    gains = array[:, 0]-array[:, 1]
    minimum = (sum(gains)-max(gains))/(len(gains)-1)
    nonmodal = len(cues)-max(Counter(cues).values())
    enough = (len(y) >= 30 and varying >= 5 and nonmodal >= 8 and
              (not binary or min(sum(y), len(y)-sum(y)) >= 8))
    status = 'открыта'
    if enough:
        if added >= base or slope <= 0:
            status = 'отклонена'
        elif added <= .99*min(base, donor, fixed) and minimum > 0:
            status = 'кандидат'
    metric = 'Брайер' if binary else 'MAE'
    report = (f'n={len(y)}, дат {len(gains)}. {metric} {base:.7f} → {added:.7f}, '
              f'подстановка {donor:.7f}, константа {fixed:.7f}.')
    note = (f'Дат с изменением признака {varying}, немодальных значений {nonmodal}, '
            f'случаев с заменой {changed}. Дат с выигрышем {sum(gains>0)}, '
            f'наклон {slope:+.6f}, минимум без даты {minimum:+.7f}.')
    if binary:
        note += f' Событий {int(y.sum())}.'
    if not enough:
        note += ' Мало данных по правилам отбора.'
    return report, status, note


def main(root):
    keys = [line.split('\t')[0] for line in Path(__file__).with_name('ideas.tsv').read_text().splitlines()]
    assert keys == ['inside-'+suffix for suffix in
                    'bank rms cross skew flank chord cover both mirror focus repair bias'.split()]
    eligible = {d: triples(tags) for d, tags in sorted(read(root).items())}
    print('eligible', {d: len(seq) for d, seq in eligible.items()}, file=sys.stderr)
    cases = [(d, t) for d, seq in eligible.items() if len(seq) >= 2 for t in seq]
    stats = {c: features(c.gaps) for d, t in cases for c in t}
    for c, values in stats.items():
        assert values == fractions(c.gaps), c.row
    print('cases', len(cases), 'rows', len(stats), file=sys.stderr)
    for k, key in enumerate(keys):
        print(key, *score(key, k, cases, stats), sep='\t')


if __name__ == '__main__':
    main(Path(sys.argv[1]))
