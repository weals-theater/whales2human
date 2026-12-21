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
    require(daily, "012903394c1c295b3ac0057cdbd06cd655aac74b289592f0a533c2d9d0c208b7")
    with daily.open() as f:
        meta = {date.fromisoformat(x["date"]): x for x in csv.DictReader(f)}
    ok = lambda v: v not in ("", "#N/A")
    context_days = [(d,n,r) for d,n,r in rows if d in meta and r["loc"] == "GAL" and r["clan_name"] == meta[d]["clan"]]
    print("context matched", len(context_days))
    for name, field, cut in (("familiar","ppi_history",2),("rainratio","rain_total_mm",4),
                             ("bottomlink","bottom_m",2)):
        days = Counter(d for d,n,r in context_days if n>=cut and meta[d][field]
                       and (name=="rainratio" or ok(r["coda_type"])))
        cells = defaultdict(list)
        for d,count in sorted(days.items()):
            if count>=10:
                cells[meta[d]["clan"],d.year].append(d)
        if name=="familiar":
            used = [d for v in cells.values() if len(v)>=4 for d in v[1:]]
        else:
            used = [d for v in cells.values() if len(v)>=4 for d in v]
        print(name,len(used),len({d.year for d in used}),sum(len(v)>=4 for v in cells.values()))
    local = defaultdict(Counter)
    seasons = defaultdict(Counter)
    counts = Counter()
    for d,n,r in rows:
        c,a,t = r["clan_name"],r["loc"],r["coda_type"]
        if n<2 or not ok(c):
            continue
        if ok(t) and ok(r["latitude"]) and ok(r["longitude"]):
            local[d,c,t,int(r["nclicks"])][r["latitude"],r["longitude"]]+=1
        if ok(t):
            seasons[a,c,d.year,d][t]+=1
        if n>=4:
            counts[d,c,int(r["nclicks"])]+=1
    support("footprint",[k[0] for k,v in local.items() if sum(m>=2 for m in v.values())>=2])
    units=defaultdict(list)
    for (a,c,y,d),v in sorted(seasons.items()):
        if v.total()>=10:
            units[a,c,y].append(d)
    support("dominant",[d for days in units.values() for d in days[2:]])
    support("foreignlead",[d for (a,c,y),v in units.items() for d in v[1:] if any(
        b==a and z!=c and t==y and u[0]<d for (b,z,t),u in units.items())])
    support("namedpoor",[k[0] for k,v in counts.items() if v>=5])
    support("bandcycle",[d for d,n,r in gal if n>=3 and set(r["autovpkcodastr"][:3])==set("ai")
                         and len(r["autovpkcodastr"])>=3])
    for key, table in [("S02",rows), ("S03",gal)]:
        support("speedflat "+key,[d for d,n,r in table if n>=3 and float(r["ICI1"])!=float(r["ICI3"])])
        support("secondpulse "+key,[d for d,n,r in table if n>=5 and float(r["ICI1"])!=float(r["ICI2"])])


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
        counts=Counter()
        counts["handoff"]=sum(all(sum((u>=t-1)&(u<t))>=2 for u in (a,b)) for t in range(start+1,end))
        for key,(u,levels) in tracks.items():
            v=next(z for k,(z,_) in tracks.items() if k!=key)
            for j,t in enumerate(u):
                if not (start<=t<end) or j<3 or j+3>=len(u) or u[j+3]>=end:
                    continue
                if not np.isfinite(levels[j-3:j+4]).all():
                    continue
                counts["moved"]+=1
                i=np.searchsorted(v,t-.10,side="right")-1
                if i>=3 and v[i]>=t-1 and v[i-3]>=start:
                    counts["loudlane"]+=1
        print(scene,dict(counts))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("s02", "s03", "pdf", "script", "context"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    pacific(args.s02, args.s03, args.context)
    mauritius(args.pdf, args.script)
