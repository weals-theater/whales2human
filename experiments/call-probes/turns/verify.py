"""Reproduce every score from scalar same-day replacements and a separate QR fit."""
from collections import Counter
from math import log, sqrt
from pathlib import Path
from statistics import fmean, pstdev, median
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from screen import SEC, fractions, read, triples


def model(xs, ys):
    scale = [s if s >= 1e-12 else 1 for s in map(pstdev, zip(*xs))]
    design = [[1, *row] for row in xs]
    penalty = np.diag([0]+[sqrt(10)*s for s in scale])
    q, r = np.linalg.qr(np.vstack((design, penalty)))
    b = np.linalg.solve(r, q.T@np.r_[ys, np.zeros(len(penalty))])
    return lambda row: b[0]+sum(a*z for a, z in zip(b[1:], row, strict=True)), b[-1]*scale[-1]


def check(rows, k, text):
    key, score, verdict, note = text.split('\t')
    event = key == 'inside-both'
    data = []
    for day, (p, a, b) in rows:
        history = [log((a.start-p.start)/SEC)]
        for c in (a, p):
            g = c.gaps
            history += [log(len(g)), log(sum(g)), log(g[0]), log(g[-1]), log(median(g))]
        history += [float(fractions(p.gaps)[k])]
        data.append((day, history, float(fractions(a.gaps)[k]), float(fractions(b.gaps)[k])))
    gains, dates = [], sorted({r[0] for r in data})
    varying, changed, metrics = 0, 0, []
    for held in dates:
        train = [r for r in data if r[0] != held]
        test = [r for r in data if r[0] == held]
        y = [r[-1] for r in train]
        plain, _ = model([r[1] for r in train], y)
        aug, slope = model([x+[v] for _, x, v, _ in train], y)
        const = fmean(y) if event else median(y)
        varying += len(set(r[2] for r in test)) > 1
        frame = []
        for i, (_, x, v, truth) in enumerate(test):
            def loss(pred):
                if event:
                    return (truth-min(max(0., pred), 1.))**2
                return abs(truth-pred)
            donors = [r[2] for j, r in enumerate(test) if j != i]
            changed += any(c != v for c in donors)
            frame.append([loss(plain(x)), loss(aug(x+[v])),
                          fmean(loss(aug(x+[c])) for c in donors), loss(const)])
        scores = list(map(fmean, zip(*frame)))
        gains.append(scores[0]-scores[1])
        metrics.append(scores+[slope])
    a, b, c, d, slope = map(fmean, zip(*metrics))
    leave = min(fmean(gains[:i]+gains[i+1:]) for i in range(len(gains)))
    minority = len(data)-max(Counter(r[2] for r in data).values())
    assert f'n={len(data)}, дат {len(dates)}.' in score
    assert f'{a:.7f} → {b:.7f}, подстановка {c:.7f}, константа {d:.7f}.' in score
    assert f'признака {varying}, немодальных значений {minority}, случаев с заменой {changed}' in note
    assert f'выигрышем {sum(g>0 for g in gains)}, наклон {slope:+.6f}, минимум без даты {leave:+.7f}' in note
    supported = len(data) >= 30 and varying >= 5 and minority >= 8
    if event:
        positives = int(sum(r[3] for r in data))
        assert f'Событий {positives}.' in note
        supported &= 8 <= positives <= len(data)-8
    expected = 'открыта'
    if supported and (a <= b or slope <= 0):
        expected = 'отклонена'
    elif supported and leave > 0 and all(b <= .99*v for v in (a, c, d)):
        expected = 'кандидат'
    assert expected == verdict
    print(key, len(rows), verdict)


if __name__ == '__main__':
    seq = [(day, triples(tags)) for day, tags in read(Path(sys.argv[1])).items()]
    sample = [(d, tri) for d, kept in seq if len(kept) > 1 for tri in kept]
    scores = Path(__file__).with_name('results.tsv').read_text().splitlines()
    assert len(scores) == 12
    for k, line in enumerate(scores):
        check(sample, k, line)
