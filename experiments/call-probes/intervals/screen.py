"""Does the ending escape its opening range? Two-way transfer."""
import csv
from collections import Counter
from datetime import datetime
from fractions import Fraction
from hashlib import sha256
from math import log
from pathlib import Path
import sys

import numpy as np


HASH = ["53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45",
        "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf"]


def features(gaps):
    A,B,C,*g = gaps
    L,M,H = sorted((A,B,C))
    S = A+B+C
    a,b,c = map(log,(A,B,C))
    base = [a,b,c,log(S),L/S,M/S,H/S]
    cue = [C>max(A,B),A>max(B,C),-abs(2*B-L-H)/S,len({A,B,C})<3,L<B<H,
           B<min(A,C),(abs(B-C)-abs(B-A))/S,gaps[:3].index(H)+1,
           -abs(b-c),-abs(a-c),(A-B)*(C-B)>0,max(0,a-c),abs(2*M-L-H)/S]
    first = g[0]
    front = next((i for i,x in enumerate(g) if not L<=x<=H),len(g))
    until = next((i for i,x in enumerate(g) if not L<x<H),len(g))
    above,below = max(g)>H,min(g)<L
    y = [above,below,above and below,any(x in (A,B,C) for x in g),
         abs(first-M)<min(abs(first-L),abs(first-H)),(2*C-L-H)*(2*first-L-H)<0,
         sum(not L<=x<=H for x in g)/len(g),sum(x for x in g if x>M)/sum(g),
         sum(g[:front])/S,until,max(0,log(max(g)/H)),max(0,log(L/g[-1])),
         sum(min(abs(log(x/z)) for z in (L,M,H)) for x in g)/len(g)]
    # Separate integer boundary calculation on the original decimal lattice.
    from math import lcm
    tick = lcm(*(x.denominator for x in gaps))
    i,j,k,*tail = [int(tick*x) for x in gaps]
    l,m,h = sorted((i,j,k))
    outside = [x for x in tail if x<l or x>h]
    step = 0
    for x in tail:
        if x<=l or x>=h:
            break
        step += 1
    t = tail[0]
    alt = [any(x>h for x in tail),any(x<l for x in tail),
           bool(outside) and min(outside)<l<h+1<=max(outside),
           bool(set(tail)&{l,m,h}),l<m<h and l+m<2*t<m+h,
           min(2*k,2*t)<l+h<max(2*k,2*t),len(outside)/len(tail),
           1-sum(x for x in tail if x<=m)/sum(tail),
           sum(tail[:tail.index(outside[0]) if outside else len(tail)])/(i+j+k),
           step,max(0,log(max(tail))-log(h)),max(0,log(l)-log(tail[-1])),
           np.mean([min(abs(log(x)-log(p)) for p in (i,j,k)) for x in tail])]
    assert all(abs(x-z)<1e-12 for x,z in zip(y,alt,strict=True))
    return tuple(list(map(float,r)) for r in (base,cue,y))


def load(path,index):
    assert sha256(path.read_bytes()).hexdigest()==HASH[index]
    rows = []
    counts = Counter()
    with path.open(encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            n = int(r[("nClicks","nclicks")[index]])
            if n<5:
                counts["short"]+=1
                continue
            try:
                day = (datetime.strptime(r["date"],"%Y-%m-%d") if index else
                       datetime.strptime(r["Date"].replace("-","/"),"%d/%m/%Y"))
                gaps = [Fraction(r[f"ICI{j}"]) for j in range(1,min(n,8))]
                if min(gaps)<=0:
                    raise ValueError
            except (ValueError, ZeroDivisionError):
                counts["unusable"]+=1
                continue
            rows.append((day,*features(gaps)))
    n = Counter(r[0] for r in rows)
    days,x,c,y = map(np.asarray,zip(*(r for r in rows if n[r[0]]>1)))
    group = [np.flatnonzero(days==d) for d in sorted(set(days))]
    moved = np.arange(len(days))
    for pos in group:
        moved[pos] = np.roll(pos,-(len(pos)//2))
    print(index,dict(counts),"singleton",len(rows)-len(x),"kept",len(x),len(group),
          file=sys.stderr)
    return x,c,y,group,moved


def fit(x,y,z):
    mu,sd = x.mean(0),x.std(0)
    sd[sd<1e-12] = 1
    w = (x-mu)/sd
    b = np.linalg.solve(w.T@w+10*np.eye(x.shape[1]),w.T@(y-y.mean()))
    out = y.mean()+((z-mu)/sd)@b
    # Fit again in unscaled units, with a free intercept and penalty rows.
    reg = np.diag(np.r_[0.,np.sqrt(10)*sd])
    alt = np.linalg.lstsq(np.vstack([np.c_[np.ones(len(x)),x],reg]),
                          np.r_[y,np.zeros(len(reg))],rcond=None)[0]
    assert np.max(abs(alt[0]+z@alt[1:]-out))<1e-8
    assert abs(alt[-1]*sd[-1]-b[-1])<1e-8
    return out,b[-1]


def test(j,train,held,label):
    x,u,t,_,_ = train
    z,v,y,group,moved = held
    t,y = t[:,j],y[:,j]
    cue = v[:,j]
    base,_ = fit(x,t,z)
    pred,b = fit(np.c_[x,u[:,j]],t,np.c_[np.vstack([z,z]),np.r_[cue,cue[moved]]])
    indicator = j<6
    ref = np.mean(t) if indicator else np.median(t)
    cols = np.c_[base,pred[:len(y)],np.full(len(y),ref),pred[len(y):]]
    loss = (cols.clip(0,1)-y[:,None])**2 if indicator else abs(cols-y[:,None])
    daily = np.array([loss[ix].mean(0) for ix in group])
    h,a,r,s = daily.mean(0)
    gain = daily[:,0]-daily[:,1]
    drop = (sum(gain)-max(gain))/(len(group)-1)
    support = (len(y)>=30 and len(group)>=5 and len(y)-max(Counter(cue).values())>=8
               and (not indicator or min(sum(y),len(y)-sum(y))>=8))
    bad = support and (b<=0 or h<=a)
    good = support and not bad and a<=.99*min(h,r,s) and drop>0
    unit = 'Брайер' if indicator else 'MAE'
    score = (f"{label} n={len(y)}, {unit} {h:.7f} → {a:.7f}, "
             f"константа {r:.7f}, сдвиг {s:.7f}.")
    limit = (f"{label} выигрыш на {sum(gain>0)} из {len(group)} дат, "
             f"минимум без даты {drop:+.7f}, наклон {b:+.6f}.")
    return bad,good,score,limit


if __name__=="__main__":
    d,p = [load(Path(s),i) for i,s in enumerate(sys.argv[1:])]
    ideas = Path(__file__).with_name("ideas.tsv").read_text().splitlines()
    assert len(ideas)==13
    for i,line in enumerate(ideas):
        trials = test(i,p,d,"S01"),test(i,d,p,"S02")
        bad,good,score,limit = zip(*trials)
        status = "отклонена" if any(bad) else ("кандидат" if all(good) else "открыта")
        print(line.split("\t")[0]," ".join(score),status," ".join(limit),sep="\t")
