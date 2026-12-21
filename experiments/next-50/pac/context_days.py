"""Survey history, weather and bathymetry on Galapagos recording dates."""
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from itertools import combinations
from scipy.stats import rankdata
from math import comb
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



def overlap(types, refs, cap):
    n = refs.total()
    if not cap:
        return sum(nv for name,nv in types.items() if refs[name])/types.total()
    return sum(nv*(1-comb(n-refs[name],10)/comb(n,10)) for name,nv in types.items())/types.total()


def ratio(rows, center):
    def hit(r):
        gaps = [float(r["ICI"+str(j)]) for j in range(1,5)]
        return any(abs(g/np.median(gaps[:i]+gaps[i+1:])-center) <= .15+1e-12 for i,g in enumerate(gaps))
    return np.mean([hit(r) for r in rows])


def surface_distance(a,b):
    u,v = np.radians(a)
    w,z = np.radians(b)
    k = np.sin((u-w)/2)**2+np.cos(u)*np.cos(w)*np.sin((v-z)/2)**2
    return 12742*np.arcsin(np.sqrt(k))


def correlation(x,y,design=None):
    features = np.ones((len(y),1)) if design is None else design
    q = np.eye(len(y))-features@np.linalg.pinv(features)
    signal = rankdata(x,axis=1)@q
    norm = np.linalg.norm(signal,axis=1)
    target = rankdata(y)@q
    if np.linalg.norm(target)<1e-10 or norm[0]<1e-10:
        return
    return np.divide(signal@(target/np.linalg.norm(target)),norm,
                     out=np.zeros(len(norm)),where=norm>1e-10)


def group_score(key,days,table,meta,mode,rng):
    field = dict(familiar="ppi_history",rainratio="rain_total_mm",bottomlink="bottom_m")[key]
    v = np.array([float(meta[d][field]) for d in days])
    labels = [Counter(row["coda_type"] for row in table[d]) for d in days]
    def scramble(z):
        return np.vstack((z,rng.permuted(np.tile(z,(9999,1)),axis=1)))
    if key=="familiar":
        target = [overlap(current,past,mode=="cap") for past,current in zip(labels,labels[1:])]
        return correlation(scramble(v[1:]),target)
    if key=="rainratio":
        target = [ratio(table[d],1.5 if mode=="placebo" else 2) for d in days]
        return correlation(scramble(v),target)
    sites = [np.median([[float(r["latitude"]),float(r["longitude"])] for r in table[d]],axis=0) for d in days]
    i,j = map(np.asarray,zip(*combinations(range(len(days)),2)))
    lengths = [surface_distance(sites[a],sites[b]) for a,b in zip(i,j)]
    delay = [(days[b]-days[a]).days for a,b in zip(i,j)]
    match = [sum(n*labels[b][t] for t,n in labels[a].items())/labels[a].total()/labels[b].total()
             for a,b in zip(i,j)]
    regressors = np.column_stack((np.ones(len(i)),rankdata(lengths),rankdata(delay)))
    shuffled = scramble(v)
    return correlation(abs(shuffled[:,i]-shuffled[:,j]),match,regressors)


def run(s02,context):
    rows = read(s02, True)
    daily = context / "daily.csv"
    require(daily, "012903394c1c295b3ac0057cdbd06cd655aac74b289592f0a533c2d9d0c208b7")
    with daily.open() as f:
        meta = {date.fromisoformat(x["date"]): x for x in csv.DictReader(f)}
    ok = lambda v: v not in ("", "#N/A")
    context_days = [(d,n,r) for d,n,r in rows if d in meta and r["loc"] == "GAL" and r["clan_name"] == meta[d]["clan"]]
    if len(context_days)!=10598:
        raise ValueError("context join")
    for key,field,cut,modes in (("familiar","ppi_history",2,["all","cap"]),
                                 ("rainratio","rain_total_mm",4,["all","five","placebo"]),
                                 ("bottomlink","bottom_m",2,["all"])):
        for mode in modes:
            daily = defaultdict(list)
            for d,n,r in context_days:
                if n<cut or not meta[d][field] or (mode=="five" and int(r["nclicks"])!=5):
                    continue
                if key!="rainratio" and not ok(r["coda_type"]):
                    continue
                daily[d].append(r)
            groups = defaultdict(list)
            for d,v in sorted(daily.items()):
                if len(v)>=(5 if mode=="five" else 10):
                    groups[meta[d]["clan"],d.year].append(d)
            rng = np.random.default_rng(3501)
            scores, years, size = [],[],0
            for (clan,y),days in sorted(groups.items()):
                if len(days)<4:
                    continue
                rho = group_score(key,days,daily,meta,mode,rng)
                if rho is not None:
                    scores.append(rho)
                    years.append(y)
                    size += len(days)-(key=="familiar")
            if not scores:
                print(key,mode,"no comparisons")
                continue
            average = np.mean(scores,axis=0)
            out = [np.mean([g[0] for g,y in zip(scores,years) if y!=t]) for t in set(years)]
            print(key,mode,"days groups",size,len(years),"rho",average[0],"as good of 9999",
                  sum((average[1:]-average[0])*(-1 if key=="bottomlink" else 1)>=-1e-12),
                  "omit",min(out),max(out))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("s02",type=Path)
    p.add_argument("context",type=Path)
    a=p.parse_args()
    run(a.s02,a.context)
