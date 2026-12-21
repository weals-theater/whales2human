"""Replay the two-interval screen, printing four TSV columns."""
import csv
from collections import Counter, defaultdict
from datetime import datetime
from hashlib import sha256
from decimal import Decimal
from math import exp, isfinite, log
from pathlib import Path
from statistics import median
import sys

import numpy as np


def L(*values):
    return log(sum(exp(v) for v in values))


def inside(z, u, v):
    return min(u, v) < z < max(u, v)


def contrasts(a, b, c, d, e, f, *, raw):
    # The two comparisons below are strict. Preserve the original
    # decimal sums, since a log round trip can break an exact tie.
    tail = raw[5] > raw[3]+raw[4] if raw is not None else f > L(d,e)
    double = sum(raw[4:]) > sum(raw[:4]) if raw is not None else L(e,f) > L(a,b,c,d)
    ab, cd = L(a, b), L(c, d)
    difference = abs(d-c)
    yield "paired-balance", cd, -abs(ab-cd), -abs(L(e, f)-(ab+cd)/2)
    yield "swing-decay", difference, abs(b-a)-difference, -abs(f-e)
    yield "post-overshoot", max(a,b,c)-min(a,b,c), d-max(a,b,c), min(e,f) > max(a,b,c)
    yield ("interlace", difference, inside(c,a,b) != inside(d,a,b),
           inside(e,c,d) != inside(f,c,d))
    separation = max(min(c,d)-max(a,b), min(a,b)-max(c,d))
    yield ("split-median", max(a,b,c,d)-min(a,b,c,d), separation,
           inside(median([a,b,c,d]), e, f))
    if a != b and c != d and e != f:
        yield "paired-repeat", 1 if d > c else -1, (b-a)*(d-c) > 0, (d-c)*(f-e) > 0
    yield "future-crest", difference, b-max(a,c), e-max(d,f)
    yield "second-difference", difference, abs(c-2*b+a)-abs(d-2*c+b), -abs(f-3*d+2*c)
    yield "tail-accumulation", cd, d-L(b,c), tail
    yield "pair-ratio", difference, -abs((b-a)-(d-c)), -abs((f-e)-(b-a))
    bc = L(b, c)
    yield "span-doubling", cd, min(bc-ab, cd-bc), double
    yield "closest-edge", difference, -abs(d-a), abs(f-a) < abs(e-a)


def data(name, path, legacy=False):
    dom = name == "S01"
    digest = ("53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45" if dom else
              "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf")
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(path)
    pool, counts = defaultdict(list), Counter()
    with path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            counts["rows"] += 1
            if int(r["nClicks" if dom else "nclicks"]) < 7:
                counts["short"] += 1
                continue
            try:
                text = r["Date"].replace("-", "/") if dom else r["date"]
                date = datetime.strptime(text.strip(), "%d/%m/%Y" if dom else "%Y-%m-%d")
                gaps = [float(r[f"ICI{j}"]) for j in range(1, 7)]
                if not all(isfinite(v) and v > 0 for v in gaps):
                    raise ValueError
            except ValueError:
                counts["invalid"] += 1
                continue
            raw = [Decimal(r[f"ICI{j}"]) for j in range(1, 7)]
            logs = list(map(log, gaps))
            base = [*logs[:4], L(*logs[:4])]
            for k, ctrl, cue, target in contrasts(*logs, raw=None if legacy else raw):
                pool[k].append((date, [*base, ctrl, cue], target))
    print(name, dict(counts), file=sys.stderr)
    for key, rows in pool.items():
        sizes = Counter(v[0] for v in rows)
        pool[key] = [v for v in rows if sizes[v[0]] >= 2]
    return pool


def predict(train, y, test):
    sd = train.std(axis=0)
    sd[sd < 1e-12] = 1
    mean = train.mean(axis=0)
    z = (train-mean)/sd
    beta = np.linalg.solve(z.T@z + 10*np.eye(len(sd)), z.T@(y-y.mean()))
    pred = y.mean() + (test-mean)/sd@beta
    # Independent fit in original units using a free intercept and
    # penalized synthetic rows. Check every test and rotated prediction.
    x = np.column_stack((np.ones(len(train)), train))
    penalty = np.diag(np.r_[0., np.sqrt(10)*sd])
    rhs = np.r_[y, np.zeros(len(sd)+1)]
    coef = np.linalg.lstsq(np.vstack((x, penalty)), rhs, rcond=None)[0]
    np.testing.assert_allclose(pred, coef[0]+test@coef[1:], rtol=1e-8, atol=1e-9)
    return pred, beta[-1]


def assess(name, key, train, test, detail):
    _, x, y = zip(*train)
    days, z, truth = zip(*test)
    x, z, y, dates = map(np.array, (x, z, y, days))
    binary = isinstance(truth[0], bool)
    indices = [np.flatnonzero(dates == day) for day in sorted(set(days))]
    rotated = z.copy()
    for idx in indices:
        rotated[idx, -1] = np.roll(z[idx, -1], -(len(idx)//2))
    base, _ = predict(x[:, :-1], y, z[:, :-1])
    both, slope = predict(x, y, np.vstack((z, rotated)))
    added, shift = np.split(both, 2)
    fixed = np.mean(y) if binary else np.median(y)
    matrix = np.column_stack((base, added, shift, np.full(len(test), fixed)))
    errors = (matrix.clip(0,1) if binary else matrix)-np.array(truth)[:, None]
    loss = errors**2 if binary else abs(errors)
    daily = np.array([loss[idx].mean(axis=0) for idx in indices])
    if detail:
        for i, s in zip(indices, daily):
            print(name, key, dates[i[0]].date(), len(i), *s, file=sys.stderr)
    a, b, c, d = daily.mean(axis=0)
    wins = daily[:, 0]-daily[:, 1]
    omitted = (wins.sum()-wins.max())/(len(wins)-1)
    enough = len(test) >= 30 and len(daily) >= 5 and (
        not binary or min(sum(truth), len(truth)-sum(truth)) >= 8)
    status = "открыта"
    if enough:
        if b >= a or slope <= 0:
            status = "отклонена"
        elif b <= .99*a and b < min(c,d) and omitted > 0:
            status = "кандидат"
    stat = "Брайер" if binary else "MAE"
    result = (f"{name} n={len(test)}, {stat} {a:.7f} → {b:.7f}, "
              f"сдвиг {c:.7f}, константа {d:.7f}.")
    note = (f"{name} выигрыш на {sum(wins>0)} из {len(wins)} дат, "
            f"коэффициент {slope:+.6f}, минимум без одной даты {omitted:+.7f}.")
    if binary:
        note += f" Событий {sum(truth)}."
    if not enough:
        note += " Мало данных."
    return result, status, note


if __name__ == "__main__":
    legacy = "--legacy" in sys.argv[3:]
    dom = data("S01", Path(sys.argv[1]), legacy)
    pac = data("S02", Path(sys.argv[2]), legacy)
    detail = "--dates" in sys.argv[3:]
    for row in Path(__file__).with_name("ideas.tsv").read_text().splitlines():
        key = row.split("\t")[0]
        scores, states, notes = zip(assess("S01", key, pac[key], dom[key], detail),
                                    assess("S02", key, dom[key], pac[key], detail))
        verdict = ("отклонена" if "отклонена" in states else
                   "кандидат" if set(states) == {"кандидат"} else "открыта")
        print(key, " ".join(scores), verdict, " ".join(notes), sep="\t")
