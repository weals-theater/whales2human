"""Independent pair-ratio screen replay from ratios in source units."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction
from datetime import date
from hashlib import sha256
from math import log, sqrt
from pathlib import Path
from statistics import fmean, median, pstdev
import sys

import numpy as np


def read(file, pac):
    digest = ("96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf" if pac else
              "53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45")
    assert sha256(file.read_bytes()).hexdigest() == digest
    blocks = defaultdict(list)
    with file.open(encoding="utf-8-sig") as f:
        table = csv.reader(f)
        next(table)
        for r in table:
            if int(r[10 if pac else 2]) < 7:
                continue
            try:
                if pac:
                    day = date.fromisoformat(r[6])
                else:
                    day = date(*reversed(list(map(int, r[1].replace("-", "/").split("/")))))
                a,b,c,d,e,f = map(float, r[12:18] if pac else r[4:10])
            except ValueError:
                continue
            if min(a,b,c,d,e,f) <= 0:
                continue
            x = [1., log(a), log(b), log(c), log(d), log(a+b+c+d), abs(log(d/c))]
            blocks[day].append((x+[-abs(log(b*c/(a*d)))], -abs(log(f*a/(e*b)))))
    return [(d, x, y) for d, seq in sorted(blocks.items()) if len(seq) >= 2 for x, y in seq]


def check_sums(file):
    blocks = defaultdict(list)
    with file.open(encoding="utf-8-sig") as stream:
        table = csv.reader(stream)
        next(table)
        for i, row in enumerate(table, 2):
            if int(row[10]) < 7:
                continue
            try:
                day = date.fromisoformat(row[6])
                g = list(map(Fraction, row[12:18]))
            except ValueError:
                continue
            if min(g) > 0:
                blocks[day].append((i, g))
    retained = [(i, g) for group in blocks.values() if len(group) >= 2 for i, g in group]
    tail = {i: f-e-d for i, (a,b,c,d,e,f) in retained}
    span = {i: e+f-a-b-c-d for i, (a,b,c,d,e,f) in retained}
    assert tail[12994] == span[13146] == 0
    events = tuple(sum(x > 0 for x in q.values()) for q in (tail, span))
    print("Pacific exact positive counts, tail and span", events)
    assert events == (388, 721)


def run(train, test):
    _, x, y = zip(*train)
    days, z, actual = zip(*test)
    y, x, z = map(np.array, (y, x, z))
    penalty = np.diag([sqrt(10)*pstdev(col) for col in x.T])
    estimates = []
    for k in [7, 8]:
        # Solve augmented system in unscaled coordinates via QR.
        q, r = np.linalg.qr(np.vstack((x[:, :k], penalty[:k, :k])))
        coef = np.linalg.solve(r, q.T@np.r_[y, np.zeros(k)])
        estimates.append(z[:, :k]@coef)
    start, daily = 0, []
    for count in Counter(days).values():
        shifted = []
        take = slice(start, start+count)
        for j in range(count):
            source = start+(j+count//2)%count
            shifted.append(estimates[1][start+j]+coef[-1]*(z[source,-1]-z[start+j,-1]))
        predictions = [p[take] for p in estimates]+[shifted, [median(y)]*count]
        daily.append([fmean(abs(a-b) for a,b in zip(actual[take], v)) for v in predictions])
        start += count
    changes = [a-b for a,b,c,d in daily]
    print(len(days), len(daily), *[round(fmean(col), 7) for col in zip(*daily)])
    print("wins, worst omission", sum(x>0 for x in changes),
          min(fmean(changes[:j]+changes[j+1:]) for j in range(len(daily))))


if __name__ == "__main__":
    dom, pac = read(Path(sys.argv[1]), False), read(Path(sys.argv[2]), True)
    check_sums(Path(sys.argv[2]))
    run(pac, dom)
    run(dom, pac)
