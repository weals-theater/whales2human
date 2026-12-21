"""Candidate denominators only. No forecasts, target summaries or model fits."""
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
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


def support(key, days):
    print(key, "units dates", len(days), len(set(days)))


def pacific(s02, s03, context):
    rows = read(s02, True)
    gal = read(s03, False)
    daily = context / "daily.csv"
    pairs = context / "social_pairs.csv"
    require(daily, "012903394c1c295b3ac0057cdbd06cd655aac74b289592f0a533c2d9d0c208b7")
    require(pairs, "29ed7161e8d2d01a5d934029cb82e8e9b14a3945c0af6037ec75ec1d342e3d01")
    with daily.open() as f:
        meta = {date.fromisoformat(x["date"]): x for x in csv.DictReader(f)}
    with pairs.open() as f:
        links = [r for r in csv.DictReader(f) if r["year"] == "1987" and r["clan"] == "REG"
                 and r["shared_unit"] != ""]
    ok = lambda v: v not in ("", "#N/A")
    context_days = [(d,n,r) for d,n,r in rows if d in meta and r["loc"] == "GAL" and r["clan_name"] == meta[d]["clan"]]
    print("context matched", len(context_days))
    good = Counter(d for d,n,r in context_days if n>=2)
    usable = [r for r in links if min(good[date.fromisoformat(r[key])] for key in ("date_a","date_b")) >= 5]
    print("phototrace", len(usable), Counter(r["shared_unit"] for r in usable),
          len({r[k] for r in usable for k in ("date_a","date_b")}))
    for which, field in [("windfloor","wind_ms"), ("watchmix","photo_n")]:
        counts = Counter(d for d,n,r in context_days if n>=2 and meta[d][field] and
                         (which == "windfloor" or ok(r["coda_type"])))
        units = defaultdict(list)
        for d,n in counts.items():
            if n >= 10:
                units[d.year,meta[d]["clan"]].append(d)
        used = [d for v in units.values() if len(v)>=3 for d in v]
        print(which,len(used),len(set(d.year for d in used)),sum(counts[d] for d in used))
    five = [(d,r) for d,n,r in rows if n==4 and int(r["nclicks"])==5]
    support("rarepair", [d for d,r in five if d.year>=2000])
    cells = defaultdict(list)
    years = defaultdict(list)
    for d,n,r in rows:
        c,t,a = r["clan_name"],r["coda_type"],r["loc"]
        if n<2 or not ok(c):
            continue
        if ok(t):
            years[c,t,d.year].append((a,d))
        if ok(r["latitude"]) and ok(r["longitude"]):
            cells[c,a,d.year,d].append(r)
    all_hist = sorted(set((c,y) for c,t,y in years))
    support("typeexpiry", [y for c,t,y in years if len(years[c,t,y])>=3 and
                            any(z==c and u>y for z,u in all_hist)])
    print("shoreline",sum(len(v)>=5 and sum(kk[:3]==k[:3] and kk[3]<k[3] and len(vv)>=5
                for kk,vv in cells.items())>=2 for k,v in cells.items()))
    for q,l in (("mirrorai",5), ("frontload",4)):
        support(q,[d for d,n,r in gal if n>=l-1 and set(r["autovpkcodastr"][:l])=={"a","i"}
               and len(r["autovpkcodastr"])>=l])
    for name, signals in (("S02",rows),("S03",gal)):
        support("arrows "+name,[d for d,n,r in signals if n>=4 and float(r["ICI2"])!=float(r["ICI3"])])
        for q in ("timebudget", "tempoalias"):
            bins = defaultdict(list)
            for d,n,r in signals:
                if n<4 or (q=="timebudget" and (n!=4 or (name=="S02" and int(r["nclicks"])!=5))):
                    continue
                bins[d,r.get("clan_name","")].append(d)
            support(q+" "+name,[d for k,v in bins.items() if len(v)>=5 for d in v])


def mauritius(pdf, script):
    require(script, "1ac1a5b477c97d7b55a632552b7ba6fb1fd7c7594435d05fbf26f64582d459c5")
    require(pdf, "7488d49345b84da6364e8e38933ccd4db3ac206b452c4ff6d4b494ed068e38aa")
    spec = spec_from_file_location("sparring_level", script)
    source = module_from_spec(spec)
    spec.loader.exec_module(source)
    for scene, panels in sorted(source.read(pdf, False).items()):
        _, _, (x0, start), (x1, end), _ = source.PLOTS[scene]
        dt = (end-start)/(x1-x0)
        tracks = {k: (start+(x-x0)*dt, level) for k, (x, level) in panels.items()}
        a,b = [x[(x>=start)&(x<end)] for x,_ in tracks.values()]
        candidates = sorted((abs(y-x),i,j) for i,x in enumerate(a) for j,y in enumerate(b)
                            if .02<=abs(y-x)<=.08)
        seen, matched = set(), []
        for dist,i,j in candidates:
            if ("a",i) in seen or ("b",j) in seen:
                continue
            matched.append((a[i]+b[j])/2)
            seen.update([("a",i),("b",j)])
        print("turnranks",scene,sum(np.diff(sorted(matched))<=.6))
        print("quietjoin",scene,sum(all(sum((u>=t)&(u<t+2))>=3 for u in (a,b))
                              for t in range(start,end-1,2)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("s02", "s03", "pdf", "script", "context"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    pacific(args.s02, args.s03, args.context)
    mauritius(args.pdf, args.script)
