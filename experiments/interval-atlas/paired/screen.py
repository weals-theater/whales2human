"""Intact non-wearer substitutions. Input: T-789 private overlapping mark exports."""
import csv
import sys
from collections import defaultdict
from itertools import pairwise
from math import log
from pathlib import Path
from statistics import fmean

KEYS = [s.split("\t")[0] for s in Path(__file__).with_name("ideas.tsv").read_text().splitlines()]


def values(x, y):
    pooled = sorted([(v,0) for v in x]+[(v,1) for v in y])
    times, role = zip(*pooled)
    dif = [b-a for a,b in pairwise(times)]
    bins = [[(v-a)/(b-a) for v in y if a<v<b] for a,b in pairwise(x)]
    pos = [abs(t-.5) for items in bins for t in items]
    def norm(z):
        return [(v-z[0])/(z[-1]-z[0]) for v in z[1:-1]]
    def skew(z):
        return log((z[-1]-z[-2])/(z[1]-z[0]))
    return [max(dif), sum(t*t for t in dif)/(2*(times[-1]-times[0])),
            max(a+b for a,b in pairwise(dif)), fmean(i!=j for i,j in pairwise(role)),
            len({min(x,key=lambda a: abs(a-b)) for b in y})/len(x),
            fmean(pos) if pos else None, max(map(len,bins)),
            max(min(abs(v-w) for w in y) for v in x[1:-1]),
            abs(fmean(x)-fmean(y)), abs(sum(1 if v*2<times[-1]+times[0] else -1 for v in times)),
            abs(skew(x)+skew(y)), fmean(min(abs(v-w) for w in norm(y)) for v in norm(x))]


def read(path):
    with open(path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if "clip" in r:
                rec = r["clip"]
                day, scale = rec[:5], 60000
                keys = "focal_samples", "remote_samples"
            else:
                day, rec, scale = r["date"], r["rec"], 10000000
                keys = "x","y"
            xs,ys = [list(map(int,r[k].split(","))) for k in keys]
            origin = min(xs[0],ys[0])
            assert max(xs[0],ys[0]) < min(xs[-1],ys[-1])
            yield day, rec, [(v-origin)/scale for v in xs], [(v-origin)/scale for v in ys]


def mean_rows(rows):
    return tuple(map(fmean,zip(*rows)))


def compare(rows, same):
    units = [defaultdict(list) for _ in KEYS]
    for day,rec,x,y in rows:
        alternatives = []
        for d,r,_,z in rows:
            if (day==d)!=same or (same and rec==r) or len(y)!=len(z):
                continue
            k = (y[-1]-y[0])/(z[-1]-z[0])
            new = [y[0]] + [y[0]+(v-z[0])*k for v in z[1:-1]] + [y[-1]]
            alternatives.append(values(x,new))
        for j,v in enumerate(values(x,y)):
            rivals = [u[j] for u in alternatives if u[j] is not None]
            if rivals and v is not None:
                units[j][day,rec].append((v,fmean(rivals)))
    results = []
    for j,u in enumerate(units):
        daily = defaultdict(list)
        for (day,rec),pairs in u.items():
            daily[day].append(mean_rows(pairs))
        each = list(map(mean_rows,daily.values()))
        a,b = mean_rows(each)
        sign = 1 if j in (3,4) else -1
        omission = min(fmean(sign*(v-w) for k,(v,w) in enumerate(each) if k!=i)
                       for i in range(len(each))) if len(each)>1 else 0
        results.append((sum(map(len,u.values())),len(daily),a,b,sign*(a-b),omission))
    return results


def main(paths):
    groups = [list(read(p)) for p in paths]
    assert list(map(len,groups))==[278,40]
    direct = [compare(u,True) for u in groups]
    shifted = [compare(u,False) for u in groups]
    for i,key in enumerate(KEYS):
        a,b = (q[i] for q in direct)
        other = [q[i][4] for q in shifted]
        verdict = "открыта"
        if min(a[0],b[0])>=12 and a[1]>=4 and b[1]==2:
            if min(a[4],b[4]) <= 1e-12:
                verdict = "отклонена"
            elif min(a[5],b[5],*other) > 1e-12:
                verdict = "кандидат"
        result = " ".join(f"{label} {n} окон, {days} дат, {v:.7f} против {w:.7f}."
                          for label,(n,days,v,w,_,_) in zip(("S19A","S04"),(a,b)))
        detail = (f"Наихудший выигрыш без одной даты {a[5]:+.7f}, {b[5]:+.7f}. "
                  f"Замена между датами {other[0]:+.7f}, {other[1]:+.7f}.")
        print(key,result,verdict,detail,sep="\t")


if __name__=="__main__":
    main(sys.argv[1:])
