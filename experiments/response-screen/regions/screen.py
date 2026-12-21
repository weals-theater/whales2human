"""Replay the three-interval screen, printing four TSV columns."""
import csv
from collections import Counter, defaultdict
from datetime import datetime
from hashlib import sha256
from decimal import Decimal
from math import isfinite, log
from pathlib import Path
from statistics import median
import sys

import numpy as np


def contrasts(a, b, c, d, e, f, g, *, raw):
    A, B, C, D, E, F, G = raw
    S, T = B+C+D, E+F+G
    yield "trio-centre", float((D-B)/S), float((G-E)/T)
    yield "trio-middle", float(C/S), float(F/T)
    yield "trio-jump", abs(C-B)>abs(D-C), abs(F-E)>abs(G-F)
    yield "trio-inversions", (B>C)+(B>D)+(C>D), (E>F)+(E>G)+(F>G)
    yield "trio-turn", (C-B)*(D-C)<0, (F-E)*(G-F)<0
    yield ("trio-compression", -min(abs(c-b), abs(d-c), abs(d-b)),
           -min(abs(f-e), abs(g-f), abs(g-e)))
    yield "trio-skew", (b+c+d)/3-median([b,c,d]), (e+f+g)/3-median([e,f,g])
    yield "trio-concentration", float((B*B+C*C+D*D)/S**2), float((E*E+F*F+G*G)/T**2)
    yield "trio-majority", median([B,C,D])>A, median([E,F,G])>A
    yield "trio-threshold", B<A<B+C, E<A<E+F
    yield ("trio-grid", -max(abs(float(B/S)-1/3), abs(float((B+C)/S)-2/3)),
           -max(abs(float(E/T)-1/3), abs(float((E+F)/T)-2/3)))
    yield "trio-collapse", a-min(b,c,d), a-min(e,f,g)
    yield "trio-pairing", log((C+max(B,D))/(B+D)), log((F+max(E,G))/(E+G))


def data(name, path):
    dom = name == "S01"
    digest = ("53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45" if dom else
              "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf")
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(path)
    pool, counts = defaultdict(list), Counter()
    with path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            counts["rows"] += 1
            if int(r["nClicks" if dom else "nclicks"]) < 8:
                counts["short"] += 1
                continue
            try:
                text = r["Date"].replace("-", "/") if dom else r["date"]
                date = datetime.strptime(text.strip(), "%d/%m/%Y" if dom else "%Y-%m-%d")
                gaps = [float(r[f"ICI{j}"]) for j in range(1, 8)]
                if not all(isfinite(v) and v > 0 for v in gaps):
                    raise ValueError
            except ValueError:
                counts["invalid"] += 1
                continue
            raw = [Decimal(r[f"ICI{j}"]) for j in range(1, 8)]
            logs = list(map(log, gaps))
            base = [*logs[:4], log(sum(gaps[:4])), abs(logs[3]-logs[2])]
            for k, cue, target in contrasts(*logs, raw=raw):
                pool[k].append((date, [*base, cue], target))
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
    dom = data("S01", Path(sys.argv[1]))
    pac = data("S02", Path(sys.argv[2]))
    detail = "--dates" in sys.argv[3:]
    for row in Path(__file__).with_name("ideas.tsv").read_text().splitlines():
        key = row.split("\t")[0]
        scores, states, notes = zip(assess("S01", key, pac[key], dom[key], detail),
                                    assess("S02", key, dom[key], pac[key], detail))
        verdict = ("отклонена" if "отклонена" in states else
                   "кандидат" if set(states) == {"кандидат"} else "открыта")
        print(key, " ".join(scores), verdict, " ".join(notes), sep="\t")
