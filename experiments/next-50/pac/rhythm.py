"""Short masked-time and next-gap predictions. All units are previously studied."""
from decimal import Decimal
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



def check(data,title):
    x = np.array([np.mean(v,axis=0) for v in data.values()])
    m = x.mean(axis=0)
    gain = x[:,0]-x[:,1]
    rng = np.random.default_rng(3504)
    boots = rng.choice(gain,size=(10000,len(x))).mean(axis=1)
    print(title,"rows dates",sum(map(len,data.values())),len(x),"scores",m,"reduction",1-m[1]/m[0])
    print("date interval",np.quantile(boots,[.025,.975]),"wins",sum(gain>1e-12))


def rhythm(label,calls):
    full,rounding,even = (defaultdict(list) for _ in range(3))
    for d,n,r in calls:
        if n<3:
            continue
        vals = [Decimal(r["ICI"+str(j)]) for j in range(1,min(n,5)+1)]
        if vals[0]!=vals[2]:
            for recording,table in ((False,full),(True,rounding)):
                a,b,c = [int(v*1000+Decimal(".5")) if recording else float(v*1000) for v in vals[:3]]
                estimates = np.array([(a+c)/2,math.sqrt(a*c),2*a*c/(a+c)])
                table[d].append(abs(estimates-b))
        if n>=5 and vals[0]!=vals[1]:
            a,b,c,d0,target = np.log(np.array(vals[:5],float))
            change = (a-b+c-d0)/8
            estimates = np.array([d0,d0+change,d0+.25*(np.median([a,b,c,d0])-d0),d0-change])
            even[d].append(abs(estimates-target))
    check(full,label+" speedflat")
    check(rounding,label+" rounded")
    check(even,label+" secondpulse")


def cycle(calls):
    source = defaultdict(list)
    for d,n,r in calls:
        code = r["autovpkcodastr"][:3]
        if n<3 or len(code)<3 or set(code)!=set("ai"):
            continue
        a,b,c = np.log([float(r["ICI"+str(j)]) for j in range(1,4)])
        source[d].append((code[0]==code[2],code[0],abs(b-a),abs(c-a)))
    rng = np.random.default_rng(3505)
    diffs,full,matched = [],defaultdict(list),defaultdict(list)
    for day,rows in sorted(source.items()):
        idx = np.array([x[0] for x in rows])
        if not idx.any() or idx.all():
            continue
        target = np.array([x[-1] for x in rows])
        full[day].append([target[~idx].mean(),target[idx].mean()])
        shuffled = rng.permuted(np.tile(target,(9999,1)),axis=1)
        diffs.append(shuffled[:,~idx].mean(axis=1)-shuffled[:,idx].mean(axis=1))
        for is_aba,letter,contrast,truth in rows:
            if not is_aba:
                continue
            pool = [(abs(level-contrast),i,y) for i,(flag,k,level,y) in enumerate(rows)
                    if not flag and letter==k and abs(level-contrast)<=.1]
            if pool:
                matched[day].append([min(pool)[2],truth])
    print("bandcycle cases on complete days",sum(len(source[d]) for d in full))
    check(full,"bandcycle day means")
    gain = np.mean([v[0][0]-v[0][1] for v in full.values()])
    print("as good of 9999",sum(np.mean(diffs,axis=0)>=gain-1e-12))
    if matched:
        check(matched,"bandcycle matched")


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("s02",type=Path)
    p.add_argument("s03",type=Path)
    parts = p.parse_args()
    gal = read(parts.s03,False)
    cycle(gal)
    rhythm("S02",read(parts.s02,True))
    rhythm("S03",gal)
