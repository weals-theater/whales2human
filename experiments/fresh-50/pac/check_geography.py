"""Rebuild the location forecast using three-dimensional chord distances."""
from collections import defaultdict
from datetime import date
from hashlib import sha256
from math import asin, cos, log, radians, sin, dist
from pathlib import Path
from statistics import median, fmean
import csv
import sys


def surface(lat, lon):
    p, q = radians(lat), radians(lon)
    return (cos(p)*cos(q), cos(p)*sin(q), sin(p))


def compare(path):
    if sha256(path.read_bytes()).hexdigest() != "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf":
        raise ValueError("S02 v2 required")
    source = defaultdict(lambda:defaultdict(list))
    with path.open(encoding="utf-8-sig") as f:
        rows = csv.reader(f)
        next(rows)
        for v in rows:
            try:
                day = date.fromisoformat(v[6])
                lat, lon = float(v[7]),float(v[8])
            except ValueError:
                continue
            if v[0] in ("","#N/A") or int(v[10])<3 or min(map(float,v[12:14]))<=0:
                continue
            source[day.year,v[0],v[4]][day].append((lat,lon,log(float(v[13]))-log(float(v[12]))))
    cases = []
    for (year,clan,area),days in source.items():
        earlier = []
        for d,v in sorted(days.items()):
            if len(v)<5:
                continue
            lat, lon, rhythm = map(median,zip(*v))
            site = surface(lat,lon)
            if len(earlier)>=2:
                by_dist = defaultdict(list)
                for there,s in earlier:
                    by_dist[round(12742*asin(dist(site,there)/2),9)].append(abs(s-rhythm))
                if len(by_dist)>1:
                    lo,hi = min(by_dist),max(by_dist)
                    cases.append((d,area,hi-lo,fmean(by_dist[lo]),fmean(by_dist[hi]),abs(earlier[-1][1]-rhythm)))
            earlier.append((site,rhythm))
    for mode in ("all","10km","other"):
        result = defaultdict(list)
        for d,a,gap,x,y,z in cases:
            if mode=="10km" and gap<10 or mode=="other" and a=="GAL":
                continue
            result[d].append((x,y,z))
        values = [tuple(map(fmean,zip(*v))) for v in result.values()]
        print(mode,len(values),"near far recent",*map(fmean,zip(*values)))


compare(Path(sys.argv[1]))
