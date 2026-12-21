"""Independent direct quadratic losses and cross-product agreement rates."""
from collections import defaultdict
from datetime import datetime
from decimal import Decimal, ROUND_HALF_UP
from hashlib import sha256
from itertools import combinations
from math import log, fsum
from pathlib import Path
from statistics import fmean
import csv
import sys


def sweep(path, pac):
    expected = ("96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf" if pac else
                "7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d")
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(path)
    byday, cells = defaultdict(list), defaultdict(list)
    with path.open(encoding="utf-8-sig") as f:
        reader = csv.reader(f)
        next(reader)
        for r in reader:
            try:
                d = datetime.strptime(r[6] if pac else r[12], "%Y-%m-%d" if pac else "%Y%m%d").date()
            except ValueError:
                continue
            p = 12 if pac else 13
            v = [Decimal(s or "0") for s in r[p:p+4]]
            if min(v) <= 0 or pac and int(r[10]) < 5:
                continue
            cells[d, r[0] if pac else ""].append(v)
            if v[1] != v[2]:
                byday[d].append(v)
    for rounded in (False,True):
        daily = []
        for d, data in sorted(byday.items()):
            vals = []
            for v in data:
                if rounded:
                    v = [(1000*x).to_integral_value(rounding=ROUND_HALF_UP) for x in v]
                a,b,c,e = map(log,v)
                real = fsum([(b-a)**2,(c-b)**2,(e-c)**2])
                swap = fsum([(c-a)**2,(b-c)**2,(e-b)**2])
                vals.append((.5 if real==swap else int(real<swap), .5 if b==c else int(b<c)))
            daily.append(list(map(fmean, zip(*vals))))
        print("arrows rounded",rounded,len(daily),*map(fmean,zip(*daily)))

    for shift in (False,True):
        daily = defaultdict(list)
        for (day, clan), rows in cells.items():
            if len(rows)<5:
                continue
            columns = list(zip(*[[int(1000*x + (0 if shift else Decimal(".5"))) for x in v] for v in rows]))
            sums = defaultdict(list)
            for i,j in combinations(range(4),2):
                left,right = columns[i],columns[j]
                actual = fmean(a==b for a,b in zip(left,right))
                null = fmean(right.count(y) for y in left)/len(rows)
                sums[j-i==1].append(actual-null)
            daily[day].append([fmean(sums[True]), fmean(sums[False])])
        per_day = [list(map(fmean, zip(*t))) for t in daily.values()]
        print("tempoalias shift",shift,len(per_day),*map(fmean,zip(*per_day)))


sweep(Path(sys.argv[1]),True)
sweep(Path(sys.argv[2]),False)
