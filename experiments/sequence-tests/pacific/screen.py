"""Screen ten S02 questions in protocol.md. Print headerless TSV or yearly scores."""

import argparse
import csv
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from pathlib import Path

import numpy as np


HASH = "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf"
KEYS = ("gap-covariance", "pivot-positions", "boundary-warning", "rival-template",
        "duration-tail", "largest-drift", "joint-extreme", "peak-runner",
        "time-centroid", "middle-lock")


def read(path):
    if sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError("Use Pacific coda data V2 from S02")
    keys, gaps, seen = [], [], set()
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row in csv.DictReader(f):
            if int(row["nclicks"]) != 5 or "#N/A" in (row["clan_name"], row["coda_type"]):
                continue
            try:
                day = date.fromisoformat(row["date"])
            except ValueError:
                continue
            # Integer nanoseconds implement exact decimal ties for gap differences.
            g = [round(float(row[f"ICI{i}"]) * 1e9) for i in range(1, 5)]
            if min(g) <= 0:
                continue
            identity = day, row["grpvar"], row["coda_number"]
            if identity in seen or day.year != int(row["year"]):
                raise ValueError(identity)
            seen.add(identity)
            keys.append((day, row["clan_name"], row["grpvar"], row["coda_type"]))
            gaps.append(g)
    return keys, np.array(gaps, dtype=np.int64)


def rank(g):
    return np.argsort(-g, axis=-1, kind="stable")[..., :2]


def modal_position(g, labels, train, test, shortest):
    pos = rank(g)
    if shortest:
        pos[:, 1] = g.argmin(axis=1)
    count = defaultdict(Counter)
    for i in train:
        count[tuple(pos[i])][labels[i]] += 1
    common = Counter(labels[train])

    def choose(i):
        c = count[tuple(pos[i])] or common
        return min(c, key=lambda k: (-c[k], k))

    return np.array([choose(i) for i in test])


def log_duration_loss(g, fit, train, test, label):
    total = np.log(g.sum(axis=1) / 1e9)
    med = np.array([np.median(total[f]) for f in fit])
    q = np.array([np.quantile(total[f] - m, .9) for f, m in zip(fit, med)])
    shared = np.quantile(total[train] - med[label[train]], .9)
    residual = total[test] - med[label[test]]

    def loss(threshold):
        d = residual - threshold
        return np.maximum(.9 * d, -.1 * d)

    return loss(q[label[test]]), loss(shared)


def classify(keys, g, x, label, train, test, fit, add):
    ctr = np.stack([np.median(x[f], axis=0) for f in fit])
    err = x[train] - ctr[label[train]]
    matrix = err.T @ err / len(train)
    diag = np.diag(matrix.diagonal())
    delta = x[test, None, :] - ctr
    truth = label[test]

    def recognized(m):
        return ((delta @ np.linalg.inv(m)) * delta).sum(axis=2).argmin(axis=1) == truth

    add(1, test, recognized(.8 * matrix + .2 * diag), recognized(diag))
    a, b = (modal_position(g, label, train, test, s) for s in (True, False))
    add(2, test, a == truth, b == truth)

    distance = np.linalg.norm(delta, axis=2)
    pred = distance.argmin(axis=1)
    wrong = pred != truth
    first, second = np.sort(distance, axis=1)[:, :2].T
    groups = defaultdict(list)
    for j, i in enumerate(test):
        groups[keys[i][:2]].append(j)
    for unit in groups.values():
        limit = len(unit) // 5
        if limit:
            small = sorted(unit, key=lambda j: second[j] - first[j])[:limit]
            far = sorted(unit, key=lambda j: -first[j])[:limit]
            add(3, test[small], wrong[small], wrong[far])

    alternatives = np.linalg.norm(ctr[:, None, :] - ctr, axis=2)
    popular = np.tile(-np.array([len(f) for f in fit], dtype=float), (len(fit), 1))
    for matrix in (alternatives, popular):
        np.fill_diagonal(matrix, np.inf)
    other = truth[wrong]
    add(4, test[wrong], pred[wrong] == alternatives.argmin(axis=1)[other],
        pred[wrong] == popular.argmin(axis=1)[other])
    add(5, test, *log_duration_loss(g, fit, train, test, label))
    observed = np.abs(x[test] - ctr[truth]).argmax(axis=1)
    mad = np.array([np.median(abs(x[f] - c), axis=0) for f, c in zip(fit, ctr)])
    add(6, test, observed == mad.argmax(axis=1)[truth], observed == ctr.argmax(axis=1)[truth])


def centroid(g):
    return (g @ np.array([3, 2, 1, 0])) / (3 * g.sum(axis=-1))


def shuffle(keys, g, label, test, fit, rng, add):
    q90 = [np.quantile(g[f], .9, axis=0) for f in fit]
    q75 = [np.quantile(abs(g[f, 0] - g[f, 3]), .75) for f in fit]
    target = [np.median(centroid(g[f])) for f in fit]
    cells = defaultdict(list)
    for i in test:
        cells[keys[i]].append(i)
    for key in sorted(cells):
        idx = np.array(cells[key])
        if len(idx) < 5:
            continue
        z = label[idx[0]]
        real = g[idx]
        # Share each random draw across 7, 8 and 9. Draw 10 separately.
        simulated = rng.permuted(np.broadcast_to(real, (999, len(idx), 4)), axis=1)
        for q, score in (
            (7, lambda v: (v > q90[z]).sum(axis=-1) >= 2),
            (8, lambda v: abs(np.diff(rank(v), axis=-1)[..., 0]) == 1),
            (9, lambda v: abs(centroid(v) - target[z])),
        ):
            add(q, idx, score(real), score(simulated).mean(axis=0))

        edge = real[:, 0] - real[:, 3]
        centre = real[:, 1] - real[:, 2]
        shuffled = rng.permuted(np.broadcast_to(centre, (999, len(idx))), axis=1)
        keep = abs(edge) > q75[z]
        opposed = np.sign(edge[keep]) * np.sign(centre[keep]) < 0
        expected = (np.sign(edge[keep]) * np.sign(shuffled[:, keep]) < 0).mean(axis=0)
        add(10, idx[keep], opposed, expected)


def run(keys, g):
    x = np.log(g / 1e9)
    years = np.array([k[0].year for k in keys])
    labels = np.array([k[-1] for k in keys])
    scores = defaultdict(lambda: defaultdict(list))
    rng = np.random.default_rng(3702)

    def add(q, idx, a, b):
        for i, left, right in zip(idx, a, b, strict=True):
            scores[q][keys[i][:2]].append((float(left), float(right)))

    for yr in sorted(set(years)):
        valid, fit = [], []
        for code in sorted(set(labels)):
            f = np.flatnonzero((years != yr) & (labels == code))
            if len(f) >= 20 and len(set(years[f])) >= 3:
                valid.append(code)
                fit.append(f)
        test = np.flatnonzero((years == yr) & np.isin(labels, valid))
        if len(fit) < 2 or not len(test):
            continue
        label = np.searchsorted(valid, labels)
        train = np.sort(np.concatenate(fit))
        classify(keys, g, x, label, train, test, fit, add)
        shuffle(keys, g, label, test, fit, rng, add)
    return scores


def show(q, groups, detail):
    key = KEYS[q-1]
    years = defaultdict(list)
    n = Counter()
    for (day, clan), values in sorted(groups.items()):
        years[day.year].append(np.mean(values, axis=0))
        n[day.year] += len(values)
    annual = np.stack([np.mean(v, axis=0) for v in years.values()])
    if detail:
        for yr, (a, b) in zip(years, annual):
            print(key, yr, n[yr], len(years[yr]), f"{a:.9f}", f"{b:.9f}", sep="\t")
        return
    diff = (annual[:, 0] - annual[:, 1]) * (-1 if q in (5, 9) else 1)
    m, wins = len(diff), int((diff > 0).sum())
    draws = np.random.default_rng(3737).choice(diff, size=(1999, m))
    lo, hi = np.quantile(draws.mean(axis=1), [.025, .975])
    status = "открыта"
    if sum(n.values()) >= 30 and m >= 5:
        if diff.mean() <= 0:
            status = "отклонена"
        elif lo > 0 and 3 * wins >= 2 * m and diff.sum() > diff.max():
            status = "кандидат"
    a, b = annual.mean(axis=0)
    print(key, f"Сравнений {sum(n.values())}, лет {m}. A {a:.6f}, B {b:.6f}.", status,
          f"Выигрыш {diff.mean():+.6f}, 95% [{lo:+.6f}, {hi:+.6f}], лет с выигрышем {wins}/{m}.",
          sep="\t")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--detail", action="store_true")
    args = parser.parse_args()
    output = run(*read(args.directory / "pacific_coda_data.csv"))
    for q in range(1, 11):
        show(q, output[q], args.detail)
