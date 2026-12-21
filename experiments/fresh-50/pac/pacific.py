"""Temporal tests of type absence, type reuse and geographic proximity."""
from math import comb
from scipy.spatial import cKDTree
from scipy.stats import rankdata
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



def typed(t):
    return t not in ("", "#N/A")


def rare(rows):
    five = [(d, np.array([float(r["ICI"+str(j)]) for j in range(1, 5)]), typed(r["coda_type"]), r["loc"])
            for d, n, r in rows if n == 4 and int(r["nclicks"]) == 5]
    model = np.array([v for d,v,g,a in five if d.year < 2000 and g])
    test = [(d, v, g, a) for d,v,g,a in five if d.year >= 2000]
    used = np.array([v for d,v,g,a in test])

    def predict(x, v):
        return cKDTree(np.log(x)).query(np.log(v),k=5)[0][:,-1]

    score = np.column_stack((predict(model,used),predict(model.sum(axis=1, keepdims=True),
                                                              used.sum(axis=1, keepdims=True))))
    for banned in ("", "GAL"):
        group = defaultdict(list)
        for i,(d,v,g,a) in enumerate(test):
            if a != banned:
                group[d].append(i)
        auc = {}
        for d, ids in group.items():
            pos = np.array([not test[i][2] for i in ids])
            m, n = pos.sum(), len(ids)
            if 0 < m < n:
                rank = rankdata(score[ids], axis=0)
                auc[d] = (rank[pos].sum(axis=0)-m*(m+1)/2)/(m*(n-m))
        print("rarepair", banned or "all", len(model), len(test), "dates", len(auc))
        if auc:
            print("AUC shape duration", np.mean(list(auc.values()), axis=0))
            omit = [np.mean([v for d,v in auc.items() if d.year != y], axis=0)
                    for y in sorted(set(d.year for d in auc))]
            print("omit", np.min(omit,axis=0), np.max(omit,axis=0))


def recapture(rows):
    grouped = defaultdict(Counter)
    presence = defaultdict(set)
    for d, n, r in rows:
        c,t = r["clan_name"], r["coda_type"]
        if n >= 2 and typed(c):
            grouped[c,d.year][t] += 1
            presence[c,d.year,t].add(r["loc"])
    available = sorted(grouped)
    for exact in (False,True):
        layers = defaultdict(list)
        for c,y in available:
            later = [t for b,t in available if b==c and t>y]
            if not later:
                continue
            new = grouped[c,min(later)]
            total = new.total()
            k = min(20,total)
            for t,freq in grouped[c,y].items():
                if not typed(t) or freq < 3:
                    continue
                many = len(presence[c,y,t]) > 1
                repeat = int(new[t] > 0)
                chance = 1-comb(total-new[t], k)/comb(total,k)
                cat = freq if exact else int(np.digitize(freq,[6,11,21]))
                layers[c,y,cat].append((many,repeat,chance))
        effects = []
        rng = np.random.default_rng(34303)
        for key,u in sorted(layers.items()):
            mask = np.array([m for m,v,q in u])
            if mask.all() or not mask.any():
                continue
            z = np.array([(v,q) for m,v,q in u])
            weight = mask/mask.sum() - (~mask)/(~mask).sum()
            perm = rng.permuted(np.tile(weight, (9999,1)),axis=1)
            effects.append(np.vstack([weight @ z, perm @ z]))
        print("typeexpiry exact",exact,"all",sum(map(len,layers.values())),"layers",len(effects))
        if effects:
            m = np.mean(effects,axis=0)
            print("gain all capped",m[0],"as good", np.sum(m[1:] >= m[0]-1e-12,axis=0))


def proximity(rows):
    groups = defaultdict(list)
    for d,n,r in rows:
        c,a = r["clan_name"],r["loc"]
        if n<2 or not typed(c) or not typed(r["latitude"]) or not typed(r["longitude"]):
            continue
        groups[c,a,d.year,d].append((float(r["latitude"]),float(r["longitude"]),
                                     np.log(float(r["ICI2"])/float(r["ICI1"]))))
    series = {k:np.median(v,axis=0) for k,v in groups.items() if len(v) >= 5}
    cases = []
    for k, (lat,lon,g) in sorted(series.items()):
        y = []
        for key,(a,b,p) in series.items():
            if key[:3]!=k[:3] or key[3]>=k[3]:
                continue
            h = np.sin(np.radians((a-lat)/2))**2 + np.cos(np.radians(a))*np.cos(np.radians(lat))*np.sin(np.radians((b-lon)/2))**2
            arc = 2*6371*np.arcsin(np.sqrt(h))
            y.append((arc,abs(p-g),key[3]))
        if len(y) < 2:
            continue
        extreme = sorted(set(r[0] for r in y))
        if len(extreme) < 2:
            continue
        far = np.mean([q for x,q,d in y if x==extreme[-1]])
        near = np.mean([q for x,q,d in y if x==extreme[0]])
        latest = max(y,key=lambda u:u[-1])[1]
        cases.append((k[3],k[1],extreme[-1]-extreme[0],[far,near,latest]))
    for minimum,banned in ((0,""),(10,""),(0,"GAL")):
        dates = defaultdict(list)
        for d,a,difference,v in cases:
            if difference >= minimum and a != banned:
                dates[d].append(v)
        print("shoreline", minimum, banned or "all", "cases dates",sum(map(len,dates.values())),len(dates))
        if dates:
            means = np.mean([np.mean(v,axis=0) for v in dates.values()],axis=0)
            print("far near recent",means,"reduction",1-means[1]/means[0])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("s02", type=Path)
    args = p.parse_args()
    rows = read(args.s02,True)
    rare(rows)
    recapture(rows)
    proximity(rows)
