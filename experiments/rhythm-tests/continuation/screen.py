"""Which placement of the first three gaps best represents the next three?"""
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


from itertools import permutations
from math import lcm


def encode(g):
    a,b,c,d,e,f = g
    s,t = a+b+c,d+e+f
    u,v,w = x = (a/s,b/s,c/s)
    l,m,h = sorted(x)
    base = [log(z) for z in (a,b,c,s)] + [*x,l,m,h]
    base.extend((p>q)-(p<q) for p,q in ((a,b),(b,c),(c,a)))
    third = Fraction(1,3)
    cue = [abs(u-w),u-max(v,w),min(u,v)-w,-abs(v-third),abs(u-w)-min(abs(u-v),abs(v-w)),
           min(m-l,h-m),max(0,h-Fraction(1,2)),sum((z-third)**2 for z in x),
           h-2*m+l,sum(abs(z-third) for z in x),-abs(u-2*v+w),-abs(u-m),-abs(log(c/a))]
    # Order 123,132,213,231,312,321. All comparisons use exact fractions.
    y = (d/t,e/t,f/t)
    cost = [sum(abs(p[i]-y[i]) for i in range(3)) for p in permutations(x)]
    flat = sum(abs(z-third) for z in y)
    one,two,three,four,five,six = cost
    low,second,*_,high = sorted(cost)
    target = [one<six,four<one,five<one,min(one,six)<min(two,three,four,five),
              min(two,three)<min(one,four,five,six),low<second,flat<low,
              one-low,second-low,high-low,min(two,three,six)-min(one,four,five),
              low-min(one,two),min(one,three)-low]
    # Cross-check via integer mass intersections. L1 equals twice missing mass.
    tick = lcm(*(r.denominator for r in g))
    aa,bb,cc,dd,ee,ff = (int(tick*r) for r in g)
    sx,sy = aa+bb+cc,dd+ee+ff
    scale = sx*sy*3
    before = [3*sy*r for r in (aa,bb,cc)]
    after = [3*sx*r for r in (dd,ee,ff)]
    def loss(p):
        return 2*(scale-sum(min(a,b) for a,b in zip(p,after)))
    scores = {k:loss([before[int(j)-1] for j in k])
              for k in ('123','231','312','213','132','321')}
    best,nextbest,*_,worst = sorted(scores.values())
    winners = {p for p,r in scores.items() if r==best}
    identity = scores['123']
    alt = [identity<scores['321'],scores['231']<identity,scores['312']<identity,
           all(k[1]=='2' for k in winners),winners.issubset({'132','213'}),
           len(winners)==1,loss([scale//3]*3)<best]
    evens = {'123','231','312'}
    diffs = [identity-best,nextbest-best,worst-best,
             min(r for k,r in scores.items() if k not in evens)-min(scores[k] for k in evens),
             best-min(r for k,r in scores.items() if k.startswith('1')),
             min(r for k,r in scores.items() if k.endswith('3'))-best]
    assert target==alt+[Fraction(v,scale) for v in diffs]
    return tuple(list(map(float,v)) for v in (base,cue,target))


def load(path,index):
    assert sha256(path.read_bytes()).hexdigest()==HASH[index]
    records = []
    excluded = Counter()
    with path.open(encoding="utf-8-sig") as f:
        for i,r in enumerate(csv.DictReader(f),2):
            if int(r[("nClicks","nclicks")[index]])<7:
                excluded["short"]+=1
                continue
            try:
                day = datetime.strptime(r["date"],"%Y-%m-%d") if index else (
                    datetime.strptime(r["Date"].replace("-","/"),"%d/%m/%Y"))
                gaps = [Fraction(r["ICI"+str(j)]) for j in range(1,7)]
                if min(gaps)<=0:
                    raise ValueError
            except (ValueError,ZeroDivisionError):
                excluded["invalid"]+=1
                continue
            records.append((day,i,*encode(gaps)))
    n = Counter(r[0] for r in records)
    days,lines,x,c,y = map(np.asarray,zip(*(r for r in records if n[r[0]]>=2)))
    print(index,dict(excluded),"singleton",len(records)-len(x),"kept",len(x),
          len(set(days)),file=sys.stderr)
    return days,lines,x,c,y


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


def evaluate(j,train,test,label,key):
    _,_,x,u,t = train
    days,lines,z,v,y = test
    g = [np.flatnonzero(days==d) for d in sorted(set(days))]
    moved = np.arange(len(y))
    for ix in g:
        moved[ix] = np.roll(ix,-(len(ix)//2))
    y,c,t = y[:,j],v[:,j],t[:,j]
    base,_ = fit(x,t,z)
    pred,b = fit(np.c_[x,u[:,j]],t,np.c_[np.vstack([z,z]),np.r_[c,c[moved]]])
    flag = j<7
    null = t.mean() if flag else np.median(t)
    cols = np.c_[base,pred[:len(y)],np.full(len(y),null),pred[len(y):]]
    loss = (cols.clip(0,1)-y[:,None])**2 if flag else abs(cols-y[:,None])
    daily = np.array([loss[ix].mean(0) for ix in g])
    h,a,r,s = daily.mean(0)
    gain = daily[:,0]-daily[:,1]
    omit = (sum(gain)-max(gain))/(len(g)-1)
    supported = (len(y)>=30 and len(g)>=5 and len(y)-max(Counter(c).values())>=8
                 and (not flag or min(sum(y),len(y)-sum(y))>=8))
    bad = b<=0 or h<=a
    good = not bad and a<=.99*min(h,r,s) and omit>0
    worst = np.argmax(loss[:,1]-loss[:,0])
    print(label,key,"supported",supported,"events",sum(y) if flag else "-",
          "largest miss",days[worst].date(),lines[worst],y[worst],*loss[worst],file=sys.stderr)
    unit = 'Брайер' if flag else 'MAE'
    summary = (f"{label} n={len(y)}, {unit} {h:.7f} → {a:.7f}, "
               f"константа {r:.7f}, сдвиг {s:.7f}.")
    detail = (f"{label} выигрыш на {sum(gain>0)} из {len(g)} дат, "
              f"минимум без даты {omit:+.7f}, наклон {b:+.6f}.")
    return supported,bad,good,summary,detail


if __name__=="__main__":
    d,p = (load(Path(s),i) for i,s in enumerate(sys.argv[1:]))
    ideas = Path(__file__).with_name("ideas.tsv").read_text().splitlines()
    assert len(ideas)==13
    for i,line in enumerate(ideas):
        key = line.split("\t")[0]
        out = evaluate(i,p,d,'S01',key),evaluate(i,d,p,'S02',key)
        supported,bad,good,score,detail = zip(*out)
        state = ('открыта' if not all(supported) else 'отклонена' if any(bad)
                 else 'кандидат' if all(good) else 'открыта')
        print(key," ".join(score),state," ".join(detail),sep="\t")
