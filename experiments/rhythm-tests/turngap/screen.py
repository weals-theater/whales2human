"""Redistribution of gap duration. Selection and fit adapted from call-probes/turns."""

import csv
from collections import Counter, defaultdict
from datetime import date
from fractions import Fraction
from hashlib import sha256
from itertools import product, accumulate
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


def mass(g):
    n = len(g)
    bins = []
    for j in range(4):
        # On a common integer lattice 4n, each gap has width 4.
        value = 0
        for i, length in enumerate(g):
            shared = min(4*i+4,(j+1)*n)-max(4*i,j*n)
            value += max(shared,0)*length
        bins.append(Fraction(value,4*sum(g)))
    assert sum(bins)==1
    return bins


def contrasts(x,target=False):
    a,b,c,d = x
    return (a,d,b+c,a-d,a+c,c-b,sum(map(abs,x))/2,
            sum(map(abs,list(accumulate(x))[:3])),abs(a-d),max(x),
            d-c if target else a-b,a+b if target else c+d)


def history(p,a,prior,k):
    x = list(map(float,prior))
    for c in (p,a):
        g = c.gaps
        x.extend((log(len(g)),log(sum(g)/SEC),log(g[0]/SEC),log(g[-1]/SEC)))
    x += [log((a.start-p.end)/SEC),log((a.start-p.start)/SEC)]
    centred = [v-Fraction(1,4) for v in prior]
    x.extend(float(contrasts(centred,t)[k]) for t in (False,True))
    return x


def difference(a,p):
    return [x-y for x,y in zip(a,p,strict=True)]


def score(cases,masses,k,key,thin):
    cues,targets,history_rows = [],[],[]
    for d,(p,a,b) in cases:
        cues.append(contrasts(difference(masses[a],masses[p]))[k])
        targets.append(float(contrasts(difference(masses[b],masses[p]),True)[k]))
        history_rows.append(history(p,a,masses[p],k))
    days = np.asarray([day for day,t in cases])
    x,y = np.array(history_rows),np.array(targets)
    add = np.c_[x,np.array(cues,float)]
    daily,misses = [],[]
    varying = 0
    for day in sorted(set(days)):
        idx = np.flatnonzero(days==day)
        n = len(idx)
        varying += int(len({cues[i] for i in idx})>1)
        train = days!=day
        base,_ = fit(x,y,train,x[idx])
        all_cues = np.repeat(add[idx],n,axis=0)
        all_cues[:,-1] = np.tile(add[idx,-1],n)
        pred,beta = fit(add,y,train,all_cues)
        loss = abs(pred.reshape(n,n)-y[idx,None])
        actual = loss.diagonal()
        donor = (loss.sum(1)-actual)/(n-1)
        med = np.median(y[train])
        scores = np.c_[abs(y[idx]-base),actual,donor,abs(y[idx]-med),abs(y[idx])]
        daily.append([*scores.mean(0),beta])
        print(key,thin,day,n,*daily[-1],file=sys.stderr)
        for i,values in zip(idx,scores):
            loc = tuple(c.row for c in cases[i][1])
            misses.append((values[1]-values[0],day,loc,y[i],*values))
    print('miss',key,thin,*max(misses),file=sys.stderr)
    table = np.asarray(daily)
    gains = table[:,0]-table[:,1]
    floor = (sum(gains)-max(gains))/(len(gains)-1)
    minority = len(cues)-max(Counter(cues).values())
    return (*table.mean(0),len(table),varying,minority,sum(gains>0),floor)


def panel(data,thin):
    cases = []
    for day,seq in data.items():
        kept,seen = [],set()
        for tri in seq:
            if thin and any(c in seen for c in tri):
                continue
            seen.update(tri)
            kept.append((day,tri))
        if len(kept)>1:
            cases.extend(kept)
    return cases


if __name__=="__main__":
    data = {d:triples(tags) for d,tags in sorted(read(Path(sys.argv[1])).items())}
    all_rows,thin = panel(data,False),panel(data,True)
    masses = {c:mass(c.gaps) for day,t in all_rows for c in t}
    print("counts",len(all_rows),len(thin),len(masses),file=sys.stderr)
    keys = [r.split("\t")[0] for r in Path(__file__).with_name('ideas.tsv').read_text().splitlines()]
    assert keys == ['mass-'+s for s in
                    'front rear centre contrast alternate seam cost distance pivot peak split undo'.split()]
    for k,key in enumerate(keys):
        base,full,donor,med,zero,slope,n,varying,minority,wins,minimum = score(
            all_rows,masses,k,key,False)
        x,y,*_ = score(thin,masses,k,key,True)
        status = "открыта"
        if len(all_rows)>=30 and varying>=5 and minority>=8:
            if slope<=0 or full>=base:
                status = "отклонена"
            elif full<=.99*min(base,donor,med,zero) and minimum>0 and y<x:
                status = "кандидат"
        result = (f"n={len(all_rows)}, дат {n}. MAE {base:.7f} → {full:.7f}, "
                  f"подстановка {donor:.7f}, медиана {med:.7f}, ноль {zero:.7f}.")
        limit = (f"Признак меняется на {varying} датах, немодальных значений {minority}. "
                 f"Выигрыш на {wins} датах, минимум без даты {minimum:+.7f}, наклон {slope:+.6f}. "
                 f"Без повторов n={len(thin)}, {x:.7f} → {y:.7f}.")
        print(key,result,status,limit,sep="\t")
