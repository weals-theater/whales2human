"""Forecast wearer coda structure from a complete intervening coda.

Selection adapted from experiments/next-signals/both/handoff.py."""

import csv
from collections import Counter, defaultdict
from datetime import date
from fractions import Fraction
from hashlib import sha256
from itertools import product
from math import log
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
    ipis: tuple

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
            ipis = tuple(Fraction(r[f"IPI{i}"] or "0") for i in range(1, 4))
            call = Call(row, r["REC"], round(float(r["TsTo"])*SEC), gaps,
                        identity, focal, other, ipis)
            days[day.isoformat()][tag].append(call)
    return days


def select(tags):
    # Rank by known wearer calls with 3+ marks, before the pulse gate.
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
            if all(1 <= v <= 10 for c in (p, a) for v in c.ipis):
                kept.append((p, a, b))
    return sorted(kept, key=lambda t: (t[2].start, t[2].rec, t[2].row))


def structure(c):
    g = c.gaps
    n = len(g)+1
    first,second = g[:2]
    h = first+second
    duration = sum(g)
    # Each gap contributes to the times of every subsequent click.
    center = sum((n-i-1)*v for i,v in enumerate(g))/(n*duration)
    late = sum(v<min(g[:2]) for v in g[2:])/max(1,n-3)
    return [h/duration, (g.index(max(g))+1)/(n-1), log(duration/(n-1)),
            g[-1]/duration, g[-1]>max(g[:2]), first/duration, log(n*SEC/h),
            g[-1]-first, max(g)/duration, log(first*(n-1)/duration), center, late]


def build(p,a,b):
    base = []
    for c in (p,a):
        g = c.gaps
        base.extend(log(t/SEC) for t in (g[0],g[1],g[-1],sum(g[:2]),sum(g)))
        base.append(log(len(g)+1))
    base.append(log((a.start-p.start)/SEC))
    m = sorted(p.ipis)[1]
    u,v,w = a.ipis
    level = sorted(a.ipis)[1]
    x,y = abs(v-u),abs(w-v)
    d,e = [Fraction(g,SEC) for g in a.gaps[:2]]
    h = d+e
    rhythm = log(e/d)
    base.extend([*p.ipis,level,abs(m-level),sum(abs(t-r) for t,r in zip(p.ipis,p.ipis[1:])),
                 x+y,abs(log(p.gaps[1]/p.gaps[0])),abs(rhythm)])
    # Keep equal rational contrasts tied until the numerical fit.
    imbalance=(y-x)/(x+y) if x+y else 0
    cues=[imbalance*rhythm, (y/(x+y) if x+y else 0)-e/h, y/e-x/d,
          min(abs(u-m),abs(w-m))-abs(v-m), (w-2*v+u)*rhythm,
          -abs(v-u-(w-u)*d/h), (abs(u-m)-abs(w-m))/h,
          int((u-m)*(v-m)<0)+int((v-m)*(w-m)<0), abs(w-m)-abs(u-m),
          -abs(x/d-y/e), ((u+v)*d+(v+w)*e)/(2*h)-(u+v+w)/3, imbalance]
    old,new = structure(p),structure(b)
    targets = [z-r for r,z in zip(old,new)]
    for i in [3,5,9]:
        targets[i] = -abs(targets[i])
    targets[4] = new[4]
    targets[7] = old[7]*new[7]<0
    return base,cues,targets


def fit(x,y,training,testing):
    mean = x[training].mean(0)
    sd = x[training].std(0)
    sd[sd<1e-12] = 1.
    center = y[training].mean()
    z = (x-mean)/sd
    a = z[training]
    weights = np.linalg.solve(a.T@a+10*np.eye(len(sd)), a.T@(y[training]-center))
    pred = center + z[testing]@weights
    raw = np.column_stack((np.ones(len(x)),x))
    penalty = np.diag(np.r_[0.,np.sqrt(10)*sd])
    matrix = np.vstack((raw[training],penalty))
    coef = np.linalg.lstsq(matrix,np.r_[y[training],np.zeros(len(penalty))],rcond=None)[0]
    np.testing.assert_allclose(pred,raw[testing]@coef,atol=1e-8,rtol=1e-7)
    rotated = np.roll(z[testing,-1],-(testing.sum()//2))
    alternate = pred+weights[-1]*(rotated-z[testing,-1])
    raw_alt = raw[testing].copy()
    raw_alt[:,-1] = np.roll(raw_alt[:,-1],-(testing.sum()//2))
    np.testing.assert_allclose(alternate,raw_alt@coef,atol=1e-8,rtol=1e-7)
    return pred,weights[-1],alternate


def report(key,rows):
    dates,x,c,y = zip(*rows)
    binary = isinstance(y[0],bool)
    assert all(isinstance(v,bool)==binary for v in y)
    dates = np.array(dates)
    c,x,y = np.array(c,float),np.array(x,float),np.array(y,float)
    assert all(np.isfinite(v).all() for v in (c,x,y))
    daily = []
    varying = 0
    for d in sorted(set(dates)):
        test = dates==d
        train = ~test
        varying += int(np.ptp(c[test])>0)
        base = fit(x,y,train,test)[0]
        add,slope,rot = fit(np.c_[x,c],y,train,test)
        fixed = y[train].mean() if binary else np.median(y[train])
        def loss(z):
            return np.mean((np.clip(z,0,1)-y[test])**2 if binary else abs(z-y[test]))
        scores = [loss(t) for t in (base,add,rot,fixed)]+[slope]
        print(key,d,sum(test),*scores,file=sys.stderr)
        daily.append(scores)
    a,b,r,h,beta = np.mean(daily,0)
    gains = np.array([t[0]-t[1] for t in daily])
    minimum = (gains.sum()-gains.max())/(len(gains)-1)
    nonmodal = len(c)-max(Counter(c).values())
    enough = (len(y)>=30 and varying>=5 and nonmodal>=8
              and (not binary or min(sum(y),sum(1-y))>=8))
    decision = "открыта"
    if enough:
        if beta<=0 or b>=a:
            decision = "отклонена"
        elif b<=.99*a and b<min(r,h) and minimum>0:
            decision = "кандидат"
    metric = "Брайер" if binary else "MAE"
    scores = (f"S19A n={len(y)}, дат {len(daily)}. {metric} {a:.7f} → {b:.7f}, "
              f"сдвиг {r:.7f}, константа {h:.7f}.")
    note = (f"Дат с изменением признака {varying}, немодальных значений {nonmodal}. "
            f"Дат с выигрышем {sum(gains>0)}, коэффициент {beta:+.6f}, "
            f"минимум без одной даты {minimum:+.7f}.")
    if binary:
        note += f" Событий {int(sum(y))}."
    if not enough:
        note += " Мало данных."
    print(key,scores,decision,note,sep="\t")


if __name__=="__main__":
    table = Path(__file__).with_name("ideas.tsv")
    keys = [s.split("\t")[0] for s in table.read_text().splitlines()]
    assert len(keys)==len(set(keys))==12
    samples = defaultdict(list)
    used = set()
    for day,tags in sorted(read(Path(sys.argv[1])).items()):
        selected = triples(tags)
        print("selection",day,select(tags),len(selected),file=sys.stderr)
        if len(selected)<2:
            continue
        for p,a,b in selected:
            used.update((p.row,a.row,b.row))
            base,cues,targets = build(p,a,b)
            for key,feature,label in zip(keys,cues,targets,strict=True):
                samples[key].append((day,base,feature,label))
    print("distinct rows",len(used),file=sys.stderr)
    for key in keys:
        report(key,samples[key])
