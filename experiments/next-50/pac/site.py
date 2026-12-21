"""Tests of site, recent rank, cross-clan presence and missing type."""
from itertools import combinations
from scipy.stats import rankdata
from math import comb
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from pathlib import Path
import argparse
import csv
import math

import numpy as np


def require(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(path)


def read(path, pac):
    require(path, "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf" if pac else
            "7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d")
    keys = set()
    calls = []
    with path.open(encoding="utf-8-sig") as f:
        for line, r in enumerate(csv.DictReader(f), 2):
            try:
                d = date.fromisoformat(r["date"])
            except ValueError:
                continue
            key = (d, r["grpvar"], r["coda_number"]) if pac else (d, r["codanum"])
            if key in keys:
                raise ValueError((path.name, line))
            keys.add(key)
            n = min(30, int(r["nclicks"])-1) if pac else 25
            size = 0
            for j in range(1, n+1):
                v = float(r[f"ICI{j}"] or "0")
                if not math.isfinite(v) or v <= 0:
                    break
                size += 1
            calls.append((d, size, r))
    return calls



def site_km(a,b):
    p,q = np.radians(a)
    w,z = np.radians(b)
    h = np.sin((p-w)/2)**2+np.cos(p)*np.cos(w)*np.sin((q-z)/2)**2
    return 12742*np.arcsin(np.sqrt(h))


def footprint(local):
    rng = np.random.default_rng(3502)
    reports = [defaultdict(list) for _ in range(3)]
    for (d,c,t,length),cells in sorted(local.items()):
        usable = {a:rows for a,rows in cells.items() if len(rows)>=2}
        if len(usable)<2:
            continue
        ids = {}
        values = []
        for p,records in usable.items():
            ids[p] = np.arange(len(values),len(values)+len(records))
            values.extend(z for z,a in records)
        region = next(iter(usable.values()))[0][1]
        m = np.asarray(values)
        z = np.vstack((m,rng.permuted(np.tile(m,(999,1)),axis=1)))
        def difference(i,j):
            # Sorted empirical CDF integral avoids storing all pairwise distances.
            x = np.sort(z[:,i],axis=1)
            y = np.sort(z[:,j],axis=1)
            def internal(v):
                n = v.shape[1]
                return (v*(2*np.arange(n)+1-n)).sum(axis=1)
            a,b = internal(x),internal(y)
            total = internal(np.sort(np.column_stack((x,y)),axis=1))
            between = (total-a-b)/(len(i)*len(j))
            within = .5*(a/comb(len(i),2)+b/comb(len(j),2))
            return between-within
        scores = [(site_km(a,b),difference(ids[a],ids[b])) for a,b in combinations(usable,2)]
        for k in range(3):
            use = [value for km,value in scores if (k!=1 or region!="GAL") and (k!=2 or km>=5)]
            if use:
                reports[k][d].append(np.mean(use,axis=0))
    for name,group in zip(["all","nonGAL","5 km"],reports):
        print("footprint",name,"units days",sum(map(len,group.values())),len(group))
        if group:
            days = np.array([np.mean(v,axis=0) for v in group.values()])
            v = days.mean(axis=0)
            print("difference",v[0],"as good of 999",sum(v[1:]>=v[0]-1e-12))
            if len(days)>1:
                omit = (days[:,0].sum()-days[:,0])/(len(days)-1)
                print("omit",omit.min(),omit.max())


def mode(counts):
    return {name for name,q in counts.items() if q==max(counts.values())}


def daily(name,records):
    dates = defaultdict(list)
    for d,region,values in records:
        dates[d].append(values)
    print(name,"n dates",len(records),len(dates))
    if not dates:
        return
    scores = {d:np.mean(v,axis=0) for d,v in dates.items()}
    x = np.array(list(scores.values()))
    print("scores",x.mean(axis=0),"gain",np.mean(x[:,1]-x[:,0]))
    for f in (lambda d:d.year,lambda d:next(a for k,a,v in records if k==d)):
        groups = {f(d) for d in dates}
        if len(groups)>1:
            diff = [np.mean([v[1]-v[0] for d,v in scores.items() if f(d)!=i]) for i in groups]
            print("omit",min(diff),max(diff))


def dominant(seasons):
    values = []
    for (area,clan,year),group in seasons.items():
        dates = sorted(d for d,v in group.items() if len(v)>=10)
        for a,b,d in zip(dates,dates[1:],dates[2:]):
            first,second,goal = [Counter(t for t,n in group[k]) for k in (a,b,d)]
            olds,news,target = map(mode,(first,second,goal))
            if len(olds)>1 or len(news)>1 or olds==news:
                continue
            def share(u):
                return len(u & target)/len(u)/len(target)
            values.append((d,area,[share(olds),share(news),share(mode(first+second))]))
    daily("dominant",values)
    daily("dominant nonGAL",[u for u in values if u[1]!="GAL"])


def foreignlead(seasons):
    all_days = sorted((d,c,a,rows) for (a,c,y),days in seasons.items()
                      for d,rows in days.items() if len(rows)>=10)
    cases = [[],[]]
    for (area,clan,year),table in seasons.items():
        for d in sorted(k for k,v in table.items() if len(v)>=10)[1:]:
            rivals = [(t,c,v) for t,c,a,v in all_days if t<d and t.year==year and a==area and c!=clan]
            if not rivals:
                continue
            _,other,near = min(rivals,key=lambda v:(-v[0].toordinal(),v[1]))
            far = [u for t,c,a,v in all_days if c==other and t<d and (a!=area or t.year!=year) for u in v]
            past = {u for t in table if t<d for u,n in table[t]}
            fresh = [(u,n) for u,n in table[d] if u not in past]
            for fixed in (0,1):
                scores = []
                for name,n in fresh:
                    def chance(pool):
                        selected = [t for t,m in pool if not fixed or n==m]
                        k = len(selected)
                        if k<10:
                            return np.nan
                        return 1-comb(k-selected.count(name),10)/comb(k,10)
                    ref,local = chance(far),chance(near)
                    if np.isfinite([ref,local]).all():
                        scores.append((ref,local))
                if scores:
                    cases[fixed].append((d,area,np.mean(scores,axis=0)))
    for name,rows in zip(["all","same length"],cases):
        daily("foreignlead "+name,rows)


def namedpoor(samples):
    rng = np.random.default_rng(3503)
    reports = [defaultdict(list) for _ in range(3)]
    for (d,c,n),rows in sorted(samples.items()):
        if len(rows)<5:
            continue
        raw = np.array([y for area,y,u in rows])
        missing = np.array([u for area,y,u in rows])
        if missing.all() or not missing.any():
            continue
        dev = abs(raw-np.array([np.median(np.delete(raw,j)) for j in range(len(raw))]))
        ranks = rankdata(dev)
        order = np.vstack((ranks,rng.permuted(np.tile(ranks,(999,1)),axis=1)))
        k = sum(missing)
        score = (order[:,missing].sum(axis=1)-k*(k+1)/2)/(k*(len(raw)-k))
        reports[0][d].append(score)
        if 6<=n<=10:
            reports[1][d].append(score)
        if rows[0][0]!="GAL":
            reports[2][d].append(score)
    for name,g in zip(["all","6-10","nonGAL"],reports):
        print("namedpoor",name,"groups days",sum(map(len,g.values())),len(g))
        if g:
            rate = np.mean([np.mean(v,axis=0) for v in g.values()],axis=0)
            print("AUC",rate[0],"as good of 999",sum(rate[1:]>=rate[0]-1e-12))


def main(path):
    local = defaultdict(lambda:defaultdict(list))
    seasons = defaultdict(lambda:defaultdict(list))
    samples = defaultdict(list)
    for d,n,r in read(path,True):
        c,a,t = r["clan_name"],r["loc"],r["coda_type"]
        if n<2 or c in ("","#N/A"):
            continue
        length = int(r["nclicks"])
        known = t not in ("","#N/A")
        if known:
            seasons[a,c,d.year][d].append((t,length))
            if all(r[z] not in ("","#N/A") for z in ("latitude","longitude")):
                key = float(r["latitude"]),float(r["longitude"])
                rate = np.log((float(r["ICI1"])+float(r["ICI2"]))/2)
                local[d,c,t,length][key].append((rate,a))
        if n>=4:
            duration = np.log(sum(float(r["ICI"+str(j)]) for j in range(1,5)))
            samples[d,c,length].append((a,duration,not known))
    footprint(local)
    dominant(seasons)
    foreignlead(seasons)
    namedpoor(samples)


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("s02",type=Path)
    main(p.parse_args().s02)
