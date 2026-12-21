"""Five within-call checks in S02 and S03, with exact finite sample controls."""
from itertools import combinations, product
from functools import lru_cache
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



def stats(name, byday):
    m = np.asarray([np.mean(byday[d],axis=0) for d in sorted(byday)])
    omit = (m.sum(axis=0)-m)/(len(m)-1)
    draws = np.random.default_rng(34304).integers(len(m), size=(10000, len(m)))
    print(name,len(m),"means", m.mean(axis=0), "omissions", omit.min(axis=0), omit.max(axis=0))
    print("95%",np.quantile(m[draws].mean(axis=1),[.025,.975],axis=0))


def changes(w):
    return sum(a!=b for a,b in zip(w,w[1:]))


@lru_cache(None)
def mirror_prob(count, switches=None):
    words = ["".join(q) for q in product("ai", repeat=5) if q.count("a")==count
             and (switches is None or changes(q)==switches)]
    return np.mean([w==w[::-1] for w in words])


def mirrors(gal):
    for dominant in ("","a","i"):
        days = defaultdict(list)
        for d,n,r in gal:
            w = r["autovpkcodastr"][:5]
            if n<4 or len(w)<5 or set(w)!=set("ai") or (dominant and w.count(dominant)<3):
                continue
            observed = int(w==w[::-1])
            base = mirror_prob(w.count("a"))
            strict = mirror_prob(w.count("a"),changes(w))
            days[d].append((observed,base,strict,observed-base,observed-strict))
        print("mirrorai", dominant or "all", "rows", sum(map(len,days.values())))
        stats("mirror",days)


def offset(gal):
    for fix in (False,True):
        days = defaultdict(list)
        for d,n,r in gal:
            w = r["autovpkcodastr"][:4]
            if n<3 or len(w)<4 or set(w)!=set("ai"):
                continue
            times = np.r_[0, np.cumsum([float(r["ICI"+str(i)]) for i in range(1,4)])]
            resid = times/times[-1]-np.arange(4)/3
            weights = np.array([c=="a" for c in w])/w.count("a")
            days[d,w.count("a") if fix else 0].append((resid,weights))
        rng = np.random.default_rng(34305)
        records = defaultdict(list)
        for (d,c),v in sorted(days.items()):
            n = len(v)
            if n<2 and fix:
                continue
            r,w = map(np.asarray,zip(*v))
            primary = (r*w).sum(axis=1).mean()
            null = r.mean(axis=0) @ w.mean(axis=0)
            # Do not use the same call as donor in the reported contrast.
            leave = (n*null-primary)/(n-1) if n>1 else primary
            perm = rng.permuted(np.tile(np.arange(n),(9999,1)),axis=1)
            draws = (r[perm]*w).sum(axis=2).mean(axis=1)
            records[d].append((n,np.r_[primary,leave,null,draws]))
        out = []
        for d, v in records.items():
            size,sims = zip(*v)
            out.append(np.average(sims,axis=0,weights=size))
        scores = np.mean(out,axis=0)
        gains = np.array([u[0]-u[1] for u in out])
        print("frontload fix",fix,"dates",len(out),"rows",sum(n for v in records.values() for n,z in v))
        print("obs other inclusive, diff, as low of 9999",scores[:3],scores[0]-scores[1],
              sum(scores[3:]<=scores[0]+1e-12))
        print("omissions", np.min((gains.sum()-gains)/(len(gains)-1)), np.max((gains.sum()-gains)/(len(gains)-1)))


def milliseconds(r, shifted=False):
    return np.array([int(Decimal(r["ICI"+str(j)])*1000+(Decimal(0) if shifted else Decimal(".5")))
                     for j in range(1,5)])


def sortscore(g):
    a,b,c,d = g
    # Difference of reversed and true quadratic costs equals
    # 2*(log b-log c)*(log a-log d).
    return [(np.sign((b-c)*(a-d))+1)/2, (np.sign(c-b)+1)/2]


def ordering(eligible):
    for rounded in (False,True):
        days = defaultdict(list)
        for d,g,r in eligible:
            if g[1]==g[2]:
                continue
            acc,base = sortscore(milliseconds(r) if rounded else g)
            days[d].append((acc,base,acc-base))
        print("arrows",rounded,"calls",sum(map(len,days.values())))
        stats("order, ascending and gain",days)


def budget(eligible,pac):
    five = [(d,g,r) for d,g,r in eligible if (int(r["nclicks"])==5 if pac else not r["ICI5"] or float(r["ICI5"]) <= 0)]
    cutoff = np.quantile([sum(g) for d,g,r in five], .95)
    for clipped,typed in ([(False,False),(True,False)]+([(False,True)] if pac else [])):
        groups = defaultdict(list)
        for d,g,r in five:
            if clipped and sum(g)>cutoff:
                continue
            label = r.get("coda_type","") if typed else ""
            if typed and label in ("","#N/A"):
                continue
            groups[d,r.get("clan_name",""),label].append((sum(g[:2]),sum(g[2:])))
        days = defaultdict(list)
        used = 0
        for (d,c,h),v in groups.items():
            if len(v)<5:
                continue
            a,b = np.transpose(v)
            base = a.var()+b.var()
            if base<=0:
                continue
            used += len(v)
            days[d].append(1-(a+b).var()/base)
        print("timebudget clipped/typed",clipped,typed,"calls",used)
        stats("variance reduction", days)


def repeats(eligible):
    for shifted in (False,True):
        groups = defaultdict(list)
        for d,g,r in eligible:
            groups[d,r.get("clan_name","")].append(milliseconds(r,shifted))
        used = 0
        days = defaultdict(list)
        for (d,c),v in groups.items():
            if len(v)<5:
                continue
            used += len(v)
            g = np.asarray(v)
            score = defaultdict(list)
            for i,j in combinations(range(4),2):
                hits = (g[:,i]==g[:,j]).mean()
                first,second = Counter(g[:,i]),Counter(g[:,j])
                base = sum(n*second[x] for x,n in first.items())/len(v)**2
                score[j==i+1].append((hits,base,hits-base))
            near,far = np.mean(score[True],axis=0),np.mean(score[False],axis=0)
            days[d].append(np.r_[near,far[-1],near[-1]-far[-1]])
        print("tempoalias shifted", shifted, "calls",used)
        stats("near null excess far-excess difference",days)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("s02",type=Path)
    p.add_argument("s03",type=Path)
    args = p.parse_args()
    gal = read(args.s03,False)
    mirrors(gal)
    offset(gal)
    for pac in (True,False):
        print("S02" if pac else "S03")
        data = read(args.s02,True) if pac else gal
        eligible = [(d,np.array([float(r["ICI"+str(i)]) for i in range(1,5)]),r) for d,n,r in data if n>=4]
        ordering(eligible)
        budget(eligible,pac)
        repeats(eligible)
