"""P-only grids for the time of the wearer return after a local other role.

Selection adapted from experiments/response-screen/roles/screen.py."""

import csv
from collections import Counter, defaultdict
from datetime import date
from fractions import Fraction
from hashlib import sha256
from itertools import product,accumulate
from math import log, sin, cos, tau, floor
from statistics import median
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


def clocks(g):
    x = list(map(Fraction,g))
    return x[0],x[-1],median(x),sum(x[:2])/2,sum(x)/len(x),sum(x)


def r(q,t):
    return t/q-floor(t/q+Fraction(1,2))


def history(p,a):
    base = []
    for c in (p,a):
        g = c.gaps
        base.extend(log(x/SEC) for x in (g[0],g[1],g[-1],median(g),sum(g)/len(g),sum(g)))
        base.extend((log(len(g)),log(max(g)/min(g))))
    base.extend([max(p.gaps)/sum(p.gaps),log((a.start-p.end)/SEC),log((a.end-p.end)/SEC)])
    F,L,M,H,U,D = clocks(p.gaps)
    for q in (F,L,M,H,U,D,2*H):
        phi = tau*float(r(q,a.end-p.end))
        base.extend((sin(phi),cos(phi)))
    return base


def cues(p,a,donor):
    # The observed onset and end stay fixed when donor shape is substituted.
    x = [Fraction(g*sum(a.gaps),sum(donor.gaps)) for g in donor.gaps]
    f,l,m,h,u,d = clocks(x)
    F,L,M,H,U,D = clocks(p.gaps)
    ix = [v/d for v in accumulate(x[:-1])]
    ip = [v/D for v in accumulate(p.gaps[:-1])]
    nearest = [min(abs(t-s) for s in ip) for t in ix]
    def stretch(z):
        return log(max(z)/min(z))
    return [-stretch((l,L)), -median(abs(t-m) for t in x)/m,
            -abs(f/d-F/D),log(x[1]/f),-abs(f/(2*h)-F/(2*H)),
            -sum(nearest)/len(ix),stretch((l,u)),max(x)/d,
            stretch(x[:2])-stretch(x[-2:]),-max(stretch((g,M)) for g in x[:2]),
            -abs(r(U,2*h)),stretch((u,m))]


def outcomes(p,b):
    g = p.gaps
    F,L,M,H,U,D = clocks(g)
    t = b.start-p.end
    t2 = t+b.gaps[0]
    t3 = t2+b.gaps[1]
    def e(q):
        return abs(r(q,t))
    def error(pattern):
        return min(abs(t%sum(pattern)-v) for v in accumulate(pattern,initial=0))
    i = g.index(max(g))
    start = sum(g[:i])
    signs = [r(M,v) for v in (t,t2,t3)]
    def beat(x):
        return floor(x/U+Fraction(1,2))
    return [-e(L),-e(M),abs(r(D,t-F))<e(D),sin(tau*float(r(F,t))),
            e(H)-error(g[:2])/H,e(U)-error(g)/U,e(U)<e(L),
            start<t%D<start+g[i],e(H)-abs(r(H,t2)),
            min(signs)>0 or max(signs)<0,beat(t3)-beat(t)==2,e(U)-e(M)]


def fit(x,y,tr,te):
    sd=x[tr].std(0)
    sd[sd<1e-12]=1.
    mu=x[tr].mean(0)
    z=(x-mu)/sd
    off=y[tr].mean()
    beta=np.linalg.solve(z[tr].T@z[tr]+10*np.eye(len(mu)),z[tr].T@(y[tr]-off))
    pred=off+z[te]@beta
    X=np.c_[np.ones(len(x)),x]
    penalty=np.diag(np.r_[0,np.sqrt(10)*sd])
    coeff=np.linalg.lstsq(np.vstack((X[tr],penalty)),np.r_[y[tr],np.zeros(len(penalty))],rcond=None)[0]
    np.testing.assert_allclose(X[te]@coeff,pred,atol=1e-9,rtol=0)
    np.testing.assert_allclose(coeff[-1]*sd[-1],beta[-1],atol=1e-9,rtol=0)
    return pred,beta[-1],beta[-1]/sd[-1]


def evaluate(k,key,cases,donors):
    days=np.array([day for day,_ in cases])
    x=np.array([history(p,a) for day,(p,a,b) in cases])
    c=[cues(p,a,a)[k] for day,(p,a,b) in cases]
    yraw=[outcomes(p,b)[k] for day,(p,a,b) in cases]
    binary=isinstance(yraw[0],bool)
    assert all(isinstance(v,bool)==binary for v in yraw)
    y=np.array(yraw,float)
    scores,misses=[],[]
    varying=0
    changed=0
    for day in sorted(set(days)):
        test=days==day
        rows=np.where(test)[0]
        varying+=int(len({c[i] for i in rows})>1)
        base=fit(x,y,~test,test)[0]
        add,beta,slope=fit(np.c_[x,np.array(c,float)],y,~test,test)
        const=y[~test].mean() if binary else np.median(y[~test])
        matrix=np.array([[row[k] for row in donors[i]] for i in rows],float)
        shift=matrix-np.array(c,float)[test,None]
        changed+=int(np.sum(np.any(abs(shift)>1e-12,axis=1)))
        alt=add[:,None]+slope*shift
        def loss(q):
            return (np.clip(q,0,1)-y[test])**2 if binary else abs(q-y[test])
        L=np.column_stack([loss(base),loss(add),loss(alt.T).mean(0),loss(const)])
        scores.append([*L.mean(0),beta])
        print(key,day,len(rows),*scores[-1],file=sys.stderr)
        for j,i in enumerate(rows):
            ids=tuple(v.row for v in cases[i][1])
            misses.append((L[j,1]-L[j,0],day,ids,*L[j]))
    print("miss",key,*max(misses),file=sys.stderr)
    table=np.array(scores)
    a,b,rot,fixed,slope=table.mean(0)
    gain=table[:,0]-table[:,1]
    minimum=(gain.sum()-gain.max())/(len(gain)-1)
    nonmodal=len(c)-max(Counter(c).values())
    enough=(len(y)>=30 and varying>=5 and nonmodal>=8 and changed>=20
            and (not binary or min(y.sum(),len(y)-y.sum())>=8))
    status="открыта"
    if enough:
        if b>=a or slope<=0:
            status="отклонена"
        elif b<=.99*a and b<min(rot,fixed) and minimum>0:
            status="кандидат"
    metric="Брайер" if binary else "MAE"
    report=(f"n={len(y)}, дат {len(gain)}. {metric} {a:.7f} → {b:.7f}, "
            f"подстановка {rot:.7f}, константа {fixed:.7f}.")
    caveat=(f"Дат с изменением признака {varying}, немодальных значений {nonmodal}, "
            f"случаев с заменой {changed}. Дат с выигрышем {sum(gain>0)}, "
            f"наклон {slope:+.6f}, минимум без даты {minimum:+.7f}.")
    if binary:
        caveat+=f" Событий {int(y.sum())}."
    if not enough:
        caveat+=" Мало данных по правилам отбора."
    return report,status,caveat


def main(root):
    keys=[l.split("\t")[0] for l in Path(__file__).with_name("ideas.tsv").read_text().splitlines()]
    assert len(keys)==len(set(keys))==12
    source=read(root)
    eligible={d:triples(g) for d,g in sorted(source.items())}
    print("eligible", {k:len(v) for k,v in eligible.items()},file=sys.stderr)
    cases=[(d,t) for d,seq in eligible.items() if len(seq)>=2 for t in seq]
    print("cases",len(cases),"rows",len({v.row for d,t in cases for v in t}),file=sys.stderr)
    donors=[[cues(p,a,q) for j,(day,(_,q,_)) in enumerate(cases) if day==d and j!=i]
            for i,(d,(p,a,b)) in enumerate(cases)]
    for k,key in enumerate(keys):
        print(key,*evaluate(k,key,cases,donors),sep="\t")


if __name__=="__main__":
    main(Path(sys.argv[1]))
