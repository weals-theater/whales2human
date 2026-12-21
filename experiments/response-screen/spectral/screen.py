"""Conditional forecasts from S182C spectral shapes, S58B and S19A."""
from collections import Counter, defaultdict
import csv
from datetime import datetime
from hashlib import sha256

from math import log
from pathlib import Path

import sys

import numpy as np


def read(folder, name, digest, key):
    path = folder / name
    if sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError(name)
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    index = {r[key]:r for r in rows}
    assert len(index)==len(rows)
    return index


def prepare(folder):
    spectra = read(folder,"S58B/codasp.csv",
        "770af6f8057d6b88ccbf18b815015955795cbd7b20ae65733153d28cf117cb5b","codanum")
    human = read(folder,"S58B/codamd.csv",
        "e3fc6b402eeafa94a168ed215255255ed3d3acbeef2d65abe54312526b42a899","codanum")
    tags = read(folder,"S19A/retag.csv",
        "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856","codaNUM2018")
    days = defaultdict(lambda:defaultdict(list))
    for line,(key,r) in enumerate(tags.items(),2):
        stamp = r["Date"].replace("מרץ","03").replace("מאי","05")
        day = datetime.strptime(stamp,"%d-%m-%Y").date().isoformat()
        n = int(r["nClicks"])
        intervals = [round(float(r.get(f"ICI{k}") or 0)*1e7) for k in range(1,n)]
        r["g"] = intervals
        r["start"] = round(float(r["TsTo"])*1e7)
        r["end"] = r["start"] + sum(intervals)
        r["line"] = line
        r["good"] = "_" in r["REC"] and 3<=n<=41 and min(intervals)>0
        r["own"] = r["Whale"]=="1" and r["Focal"]=="1.0" and int(r["IDN"])>0
        r["other"] = r["Whale"]=="2" and r["Focal"]=="0.0" and int(r["IDN"])==0
        days[day][r["Tag"]].append(r)

    for day,group in sorted(days.items()):
        def eligible(r):
            return r["good"] and r["own"] and r["IDN"]!="9999"
        selected = max(sorted(group),key=lambda t:sum(map(eligible,group[t])))
        rivals = [r["g"] for t in group if t!=selected for r in group[t]
                  if r["own"] and len(r["g"])==4 and min(r["g"])>0]
        records = defaultdict(list)
        for r in group[selected]:
            records[r["REC"]].append(r)
        sample = []
        for seq in records.values():
            seq.sort(key=lambda r:(r["start"],r["line"]))
            starts = Counter(x["start"] for x in seq)
            def other(r):
                return r["good"] and r["other"] and starts[r["start"]]==1
            for i,(a,b) in enumerate(zip(seq,seq[1:])):
                if not (eligible(a) and starts[a["start"]]==1 and len(a["g"])==4 and other(b)
                        and 500_000<=b["start"]-a["end"]<=100_000_000):
                    continue
                if any(max(abs(x-y) for x,y in zip(q,a["g"]))<=20_000 for q in rivals):
                    continue
                prior = [r for r in seq[:i] if other(r)
                         and 500_000<=a["start"]-r["end"]<=600_000_000]
                key = a["codaNUM2018"]
                if not prior or key not in spectra or key not in human:
                    continue
                u,m = spectra[key],human[key]
                s = u["autovpkcodastr"]
                if len(s)!=5 or set(s)-set("ai") or u["focal"]!="True" or m["focal"]!="True":
                    continue
                if len({x.strip().casefold() for x in (u["whale"],m["whale"],a["Name"])})>1:
                    continue
                if abs(round(float(m["Duration"])*1e7)-sum(a["g"]))>10000:
                    continue
                sample.append((max(prior,key=lambda v:v["end"]),a,b,s,m["handv"]))
        yield from ((day,*r) for r in sorted(sample,key=lambda t:(t[1]["start"],t[1]["line"])))


def spectra(root):
    path=root/"S182C/clickspec.csv"
    if sha256(path.read_bytes()).hexdigest()!="f9a0c5589022eb77c8947ed0b7db4c271ab4d8caa739cacf15fd7b6517ab1c60":
        raise ValueError("Check S182C")
    calls=defaultdict(list)
    with path.open(encoding="utf-8-sig",newline="") as stream:
        data=csv.reader(stream)
        header=next(data)
        ix=[i for i,s in enumerate(header) if i>=2 and 2000<=float(s)<10000]
        hz=np.array([float(header[i])/1000 for i in ix])
        assert (np.diff(hz)>0).all()
        for row in data:
            calls[row[0]].append((int(row[1]),[float(row[i]) for i in ix]))
    valid={}
    for key,seq in calls.items():
        if sorted(i for i,v in seq)!=[1,2,3,4,5]:
            continue
        table=np.array([v for i,v in sorted(seq)])
        if np.isfinite(table).all() and table.min()>=0 and (table.sum(axis=1)>0).all():
            valid[key]=table
    return hz,valid


def build(p,a,b,s,manual,f,power):
    z,g,h = ([x/1e7 for x in r["g"]] for r in (p,a,b))
    levels=power.sum(axis=1)
    density=power/levels[:,None]
    cdf=density.cumsum(axis=1)
    def quantile(q):
        return f[(cdf>=q).argmax(axis=1)]
    mu=density@f
    width=quantile(.9)-quantile(.1)
    total=np.log(levels)
    adjacent=np.abs(np.diff(density,axis=0)).sum(axis=1)/2
    skip=np.abs(density[2:]-density[:-2]).sum(axis=1)/2
    low=density[:,f<4].sum(axis=1)
    high=density[:,f>=8].sum(axis=1)
    direction=np.diff(quantile(.5))
    peaks=f[density.argmax(axis=1)]>=6
    base=[log(z[0]),log(z[1]),log(z[-1]),log(len(z)+1),log(sum(z)),
          abs(log(z[1]/z[0])),log((a["start"]-p["end"])/1e7),
          *map(log,g),log(sum(g)),s.count("a"),s.count("a")>=3,
          manual=="a",manual=="i",adjacent.mean(),mu.mean(),width.mean(),
          total.mean(),np.ptp(total)]
    trials=[
        (adjacent.sum()-abs(density[0]-density[-1]).sum()/2,log((b["start"]-a["end"])/1e7)),
        (sum(direction[1:]*direction[:-1]<0),abs(log(h[1]/h[0])-log(z[1]/z[0]))),
        (width[-1]-width[0],h[0]>max(z[:2])),
        (min(low[-1]-low[0],high[-1]-high[0]),log(h[0]/z[0])),
        (adjacent[:2].sum()/adjacent.sum() if adjacent.sum()>0 else 0,log(sum(z)/sum(h))),
        (levels.argmax()==mu.argmax(),len(h)==len(z)),
        (-np.ptp(low),-abs(log(sum(h[:2])/sum(g[:2])))),
        (abs(cdf[2]-(cdf[0]+cdf[-1])/2).max(),abs(log(h[-1])-(log(h[0])+log(h[1]))/2)),
        (np.count_nonzero(peaks[1:]!=peaks[:-1]),int(np.argmax(z))!=int(np.argmax(h))),
        (abs(np.diff(total,n=2)).sum(),abs(np.diff(np.log(h))).mean()),
        (adjacent.mean()-skip.mean(),
         abs(log(h[1]/h[2]))-abs(log(h[0]/h[2])) if len(h)>=3 else None),
        (abs(np.diff(np.log(g))).argmax()==adjacent[1:].argmax(),
         abs(log(h[0]/z[0]))-abs(log(h[-1]/z[-1]))),
        (density.min(axis=0).sum(),-abs(log(h[-1]/z[-1])))]
    return base,trials


def fit(x,y,tr,te):
    mu = x[tr].mean(axis=0)
    sd = x[tr].std(axis=0)
    sd[sd<1e-12] = 1
    z = (x-mu)/sd
    m = y[tr].mean()
    w = np.linalg.solve(z[tr].T@z[tr]+10*np.eye(len(mu)),z[tr].T@(y[tr]-m))
    pred = m+z[te]@w
    raw = np.column_stack((np.ones(len(x)),x))
    pen = np.diag(np.r_[0,np.sqrt(10)*sd])
    coef = np.linalg.lstsq(np.vstack((raw[tr],pen)),np.r_[y[tr],np.zeros(len(pen))],rcond=None)[0]
    np.testing.assert_allclose(raw[te]@coef,pred,atol=1e-8)
    return pred,w[-1],z[te,-1]


def assess(key,rows):
    counts = Counter(r[0] for r in rows)
    kept = [r for r in rows if counts[r[0]]>=2]
    if not kept:
        return "Нет дат с двумя примерами.","открыта","Недостаточно данных."
    d,x,c,y = zip(*kept)
    binary = isinstance(y[0],bool)
    assert all(isinstance(v,bool)==binary for v in y)
    d,x,c,y = np.array(d),np.asarray(x,float),np.asarray(c,float),np.asarray(y,float)
    results = []
    varying = 0
    for day in sorted(set(d)):
        test = d==day
        tr = ~test
        varying += int(np.ptp(c[test])>0)
        base = fit(x,y,tr,test)[0]
        add,beta,standard = fit(np.c_[x,c],y,tr,test)
        alt = add + beta*(np.roll(standard,len(standard)//2)-standard)
        constant = y[tr].mean() if binary else np.median(y[tr])
        def loss(q):
            return np.mean((np.clip(q,0,1)-y[test])**2 if binary else abs(q-y[test]))
        scores = [loss(q) for q in (base,add,alt,constant)]+[beta]
        print(key,day,sum(test),*scores,file=sys.stderr)
        results.append(scores)
    table = np.array(results)
    a,b,rot,fixed,slope = table.mean(axis=0)
    gain = table[:,0]-table[:,1]
    minimum = (gain.sum()-gain.max())/(len(gain)-1) if len(gain)>1 else 0.
    nonmodal = len(c)-max(Counter(c).values())
    enough = (len(d)>=30 and varying>=5 and nonmodal>=8
              and (not binary or min(y.sum(),len(y)-y.sum())>=8))
    status = "открыта"
    if enough:
        if b>=a or slope<=0:
            status = "отклонена"
        elif b<=.99*a and b<min(rot,fixed) and minimum>0:
            status = "кандидат"
    metric = "Брайер" if binary else "MAE"
    report = (f"n={len(d)}, дат {len(gain)}. {metric} {a:.7f} → {b:.7f}, "
              f"сдвиг {rot:.7f}, константа {fixed:.7f}.")
    caveat = (f"Дат с изменением признака {varying}, немодальных значений {nonmodal}. "
              f"Дат с выигрышем {sum(gain>0)}, "
              f"наклон {slope:+.6f}, минимум без даты {minimum:+.7f}.")
    if binary:
        caveat += f" Событий {int(y.sum())}."
    if not enough:
        caveat += " Мало данных по правилам отбора."
    return report,status,caveat


def main(root):
    keys = [s.split("\t")[0] for s in Path(__file__).with_name("ideas.tsv").read_text().splitlines()]
    assert len(keys)==len(set(keys))==13
    data = defaultdict(list)
    cases = list(prepare(root))
    print("eligible",len(cases),"distinct P/A/B rows",
          len({r["line"] for item in cases for r in item[1:4]}),file=sys.stderr)
    f,table=spectra(root)
    for d,p,a,b,s,m in cases:
        code=a["codaNUM2018"]
        if code not in table:
            continue
        base,trials = build(p,a,b,s,m,f,table[code])
        for k,(cue,target) in zip(keys,trials,strict=True):
            if target is not None:
                data[k].append((d,base,cue,target))
    print("with spectra",len(data[keys[0]]),"before date rule",file=sys.stderr)
    for k in keys:
        print(k,*assess(k,data[k]),sep="\t")


if __name__=="__main__":
    main(Path(sys.argv[1]))
