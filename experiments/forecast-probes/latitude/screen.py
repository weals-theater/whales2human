"""Thirteen tests of which forecast will have less cumulative mark error."""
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


def proposals(x,y,z):
    a,b,c = map(log,(x,y,z))
    l,m,h = sorted((x,y,z))
    u = (x+y)/2
    total = x+y+z
    yield abs(c-b), ((y+z)/2,)*2, (z,z)
    yield -abs(c-a), (y,z), (z,z)
    yield (y-x)*(z-y)<0, (y,x), (x,y)
    yield abs(a-(b+c)/2), (x,y), (x,x)
    yield (y-x)*(z-y)>0, ((3*z-y)/2,2*z-y), (z,z)
    yield -abs(float(y/total)-1/3), (total/3,)*2, (x,z)
    yield (h-m)/total, ((l+m)/2,)*2, (m,m)
    yield (m-l)/total, ((h+m)/2,)*2, ((z+m)/2,)*2
    yield y>max(x,z), (h,l), (m,h)
    yield (h-l)/total, ((l+m)/2,(h+m)/2), (l,h)
    yield -abs(a-b), ((z+u)/2,u), (u,u)
    yield x>y+z, (z,x), (x,z)
    yield -abs(x+z-2*y)/total, (z+(z-x)/2,2*z-x), (2*z-y,3*z-2*y)


def contests(g):
    a,b,c,d,e = g
    total = a+b+c
    base = list(map(log,(a,b,c,total)))
    for j,(cue,x,y) in enumerate(proposals(a,b,c)):
        if min(*x,*y)<=0 or x==y:
            continue
        loss = [abs(d-r)+abs(d+e-r-s) for r,s in (x,y)]
        # Recheck every winner and tie with integer marks on the same clock.
        from math import lcm
        ticks = lcm(*(u.denominator for u in (*g,*x,*y)))
        i,k = int(d*ticks),int((d+e)*ticks)
        costs = [abs(int(v[0]*ticks)-i)+abs(int(sum(v)*ticks)-k) for v in (x,y)]
        assert all(n==z*ticks for n,z in zip(costs,loss))
        yield (j,base+[float(abs(x[0]-y[0])/total),float(abs(sum(x)-sum(y))/total),float(cue)],
               int(loss[0]<loss[1]),int(loss[0]==loss[1]))


def table(path,index):
    if sha256(path.read_bytes()).hexdigest()!=HASH[index]:
        raise ValueError(path)
    pools = [[] for _ in range(13)]
    counts = Counter()
    with path.open(encoding="utf-8-sig") as f:
        for line,r in enumerate(csv.DictReader(f),2):
            if int(r[("nClicks","nclicks")[index]])<6:
                counts["short"]+=1
                continue
            try:
                day = (datetime.strptime(r["date"],"%Y-%m-%d") if index else
                       datetime.strptime(r["Date"].replace("-","/"),"%d/%m/%Y"))
                gaps = [Fraction(r[f"ICI{j}"]) for j in range(1,6)]
                if min(gaps)<=0:
                    raise ValueError
            except ValueError:
                counts["invalid"]+=1
                continue
            counts["valid"]+=1
            for j,x,y,tie in contests(gaps):
                pools[j].append((day,line,x,y,tie))
    print(index,dict(counts),file=sys.stderr)
    for j,p in enumerate(pools):
        n = Counter(r[0] for r in p)
        d,line,x,y,tie = map(np.asarray,zip(*(r for r in p if n[r[0]]>1)))
        print(index,j+1,"abstain",counts["valid"]-len(p),"singletons",len(p)-len(x),
              "ties",sum(tie),"wins",sum(y),file=sys.stderr)
        yield d,x,y,line


def forecast(x,y,z):
    m,s = x.mean(0),x.std(0)
    s[s<1e-12]=1
    v = (x-m)/s
    w = np.linalg.solve(v.T@v+10*np.eye(len(s)),v.T@(y-y.mean()))
    pred = y.mean()+(z-m)/s@w
    aug = np.column_stack([np.ones(len(x)),x])
    pen = np.diag(np.r_[0.,np.sqrt(10)*s])
    beta = np.linalg.lstsq(np.vstack([aug,pen]),np.r_[y,np.zeros(len(s)+1)],rcond=None)[0]
    np.testing.assert_allclose(pred,beta[0]+z@beta[1:],atol=1e-9,rtol=1e-9)
    return pred.clip(0,1),w[-1]


def score(key,src,test,name):
    _,x,t,_ = src
    d,z,y,lines = test
    days = sorted(set(d))
    ix = [np.flatnonzero(d==k) for k in days]
    shift = z.copy()
    for a in ix:
        shift[a,-1] = np.roll(z[a,-1],-(len(a)//2))
    base,_ = forecast(x[:,:-1],t,z[:,:-1])
    cue,slope = forecast(x,t,z)
    alt,_ = forecast(x,t,shift)
    pred = np.c_[base,cue,np.full(len(y),t.mean()),alt]
    loss = (pred-y[:,None])**2
    daily = np.array([loss[a].mean(0) for a in ix])
    b,c,k,r = daily.mean(0)
    diff = daily[:,0]-daily[:,1]
    worst = (sum(diff)-max(diff))/(len(diff)-1)
    support = len(y)>=30 and len(days)>=5 and min(sum(y),len(y)-sum(y))>=8
    bad = support and (slope<=0 or c>=b)
    passed = support and slope>0 and c<=.99*min(b,k,r) and worst>0
    i = np.argmax(loss[:,1]-loss[:,0])
    print(name,key,"worst",lines[i],d[i].date(),y[i],*loss[i],file=sys.stderr)
    if "--dates" in sys.argv:
        for day,score in zip(days,daily):
            print(name,key,day.date(),*score,file=sys.stderr)
    return (bad,passed,
            f"{name} n={len(y)}, Брайер {b:.7f} → {c:.7f}, частота {k:.7f}, сдвиг {r:.7f}.",
            f"{name} выигрыш на {sum(diff>0)} из {len(days)} дат, минимум без одной даты {worst:+.7f}, коэффициент {slope:+.6f}.")


if __name__=="__main__":
    keys = [s.split("\t")[0] for s in Path(__file__).with_name("ideas.tsv").read_text().splitlines()]
    for key,a,b in zip(keys,table(Path(sys.argv[1]),0),table(Path(sys.argv[2]),1),strict=True):
        runs = [score(key,b,a,"S01"),score(key,a,b,"S02")]
        status = ("отклонена" if any(x[0] for x in runs) else
                  "кандидат" if all(x[1] for x in runs) else "открыта")
        print(key," ".join(x[2] for x in runs),status," ".join(x[3] for x in runs),sep="\t")
