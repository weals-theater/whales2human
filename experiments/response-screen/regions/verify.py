"""Independent 13-question replay, exact fractions and QR in original units."""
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


def statistics(a, x, y, z):
    total = x+y+z
    u,v,w = sorted((x,y,z))
    return [(x+2*y+3*z)/total-2, y/total, (y-x)**2 > (z-y)**2,
            sum(left > right for left,right in [(x,y),(y,z),(x,z)]),
            y < min(x,z) or y > max(x,z), -log(min(v/u,w/v)), log(u*w/(v*v))/3,
            sum((p/total)**2 for p in (x,y,z)), sum(p>a for p in (x,y,z)) >= 2,
            0 < a-x < y, -max(abs(3*x-total),abs(3*z-total))/(3*total),
            log(a/u), log(max(x+y,y+z)/(x+z))]


def read(file, pac):
    digest = ("96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf" if pac else
              "53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45")
    assert sha256(file.read_bytes()).hexdigest() == digest
    blocks = defaultdict(list)
    with file.open(encoding="utf-8-sig") as f:
        table = csv.reader(f)
        next(table)
        for r in table:
            if int(r[10 if pac else 2]) < 8:
                continue
            try:
                if pac:
                    day = date.fromisoformat(r[6])
                else:
                    day = date(*reversed(list(map(int, r[1].replace("-", "/").split("/")))))
                g = list(map(Fraction, r[12:19] if pac else r[4:11]))
            except ValueError:
                continue
            if min(g) <= 0:
                continue
            a,b,c,d,e,f,h = g
            base = [1., log(a), log(b), log(c), log(d), log(a+b+c+d), abs(log(d/c))]
            blocks[day].append((base, statistics(a,b,c,d), statistics(a,e,f,h)))
    return [(d, *r) for d, seq in sorted(blocks.items()) if len(seq) >= 2 for r in seq]


def run(train, test, i, result, notes):
    def parts(rows):
        matrix = np.array([x+[u[i]] for d,x,u,y in rows], dtype=float)
        return matrix, np.array([y[i] for d,x,u,y in rows],dtype=float)
    x, y = parts(train)
    z, actual = parts(test)
    binary = isinstance(test[0][-1][i], bool)
    sd = [pstdev(col) for col in x.T]
    penalty = np.diag([sqrt(10)*s for s in sd])
    estimates = []
    for k in [7, 8]:
        q, r = np.linalg.qr(np.vstack((x[:, :k], penalty[:k, :k])))
        coef = np.linalg.solve(r, q.T@np.r_[y, np.zeros(k)])
        estimates.append(z[:, :k]@coef)
    start, daily = 0, []
    const = fmean(y) if binary else median(y)
    for count in Counter(row[0] for row in test).values():
        shifted = []
        take = slice(start, start+count)
        for j in range(count):
            source = start+(j+count//2)%count
            shifted.append(estimates[1][start+j]+coef[-1]*(z[source,-1]-z[start+j,-1]))
        predictions = [p[take] for p in estimates]+[shifted, [const]*count]
        if binary:
            daily.append([fmean((a-max(0.,min(1.,b)))**2 for a,b in zip(actual[take], v))
                          for v in predictions])
        else:
            daily.append([fmean(abs(a-b) for a,b in zip(actual[take], v)) for v in predictions])
        start += count
    changes = [a-b for a,b,_,_ in daily]
    values = [fmean(col) for col in zip(*daily)]
    minimum = min(fmean(changes[:j]+changes[j+1:]) for j in range(len(daily)))
    assert f"n={len(test)}," in result and all(f"{v:.7f}" in result for v in values)
    slope = coef[-1]*sd[-1]
    assert f"{slope:+.6f}" in notes and f"{minimum:+.7f}" in notes
    assert f"{sum(b>0 for b in changes)} из {len(daily)}" in notes
    if binary:
        assert min(actual.sum(),len(test)-actual.sum()) >= 8
        assert f"Событий {int(actual.sum())}." in notes
    assert len(test) >= 30 and len(daily) >= 5
    a,b,c,d = values
    if b >= a or slope <= 0:
        return -1
    return int(b <= .99*a and b < min(c,d) and minimum > 0)


if __name__ == "__main__":
    dom, pac = read(Path(sys.argv[1]), False), read(Path(sys.argv[2]), True)
    rows = Path(__file__).with_name("results.tsv").read_text().splitlines()
    assert len(rows) == 13
    for i,line in enumerate(rows):
        key, scored, status, notes = line.split("\t")
        first, second = scored.split(" S02 ")
        x, y = notes.split(" S02 ")
        state = min(run(pac,dom,i,first,x), run(dom,pac,i,second,y))
        assert ["отклонена","открыта","кандидат"][state+1] == status
        print(key, "checked")
