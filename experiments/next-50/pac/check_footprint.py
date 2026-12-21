"""Direct pairwise screen reconstruction."""
from collections import defaultdict
from datetime import datetime
from decimal import Decimal
from hashlib import sha256
from itertools import combinations, product
from math import log, cos, sin, asin, radians, dist
from statistics import fmean
from pathlib import Path
import csv
import sys


def parse(path):
    if sha256(path.read_bytes()).hexdigest()!="96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf":
        raise ValueError("S02 v2")
    data = {}
    position = 0
    with path.open(encoding="utf-8-sig") as f:
        lines = csv.reader(f)
        next(lines)
        for r in lines:
            try:
                day = datetime.strptime(r[6],"%Y-%m-%d").date()
            except ValueError:
                continue
            position += 1
            if any(r[k] in ("","#N/A") for k in (0,2,7,8)):
                continue
            g,h = map(Decimal,r[12:14])
            if int(r[10])<3 or min(g,h)<=0:
                continue
            data[position] = ((day,r[0],r[2],int(r[10])), (Decimal(r[7]),Decimal(r[8])),
                              r[3],log((g+h)/2),r[4])
    return data


def point(pos):
    lat,lon = map(radians,pos)
    return cos(lat)*cos(lon),cos(lat)*sin(lon),sin(lat)


def original(rows):
    cells = defaultdict(lambda:defaultdict(list))
    for group,site,tag,value,area in rows.values():
        cells[group][site].append((value,area))
    all_days = [defaultdict(list) for _ in range(3)]
    for group,sites in cells.items():
        usable = {s:events for s,events in sites.items() if len(events)>=2}
        compare = [[],[],[]]
        for p,q in combinations(usable,2):
            a,b = [[w for w,r in usable[k]] for k in (p,q)]
            within = [fmean(abs(i-j) for i,j in combinations(v,2)) for v in (a,b)]
            observed = fmean(abs(i-j) for i,j in product(a,b))-fmean(within)
            compare[0].append(observed)
            if usable[p][0][1]!="GAL":
                compare[1].append(observed)
            if 12742*asin(dist(point(p),point(q))/2)>=5:
                compare[2].append(observed)
        for k,scores in enumerate(compare):
            if scores:
                all_days[k][group[0]].append(fmean(scores))
    for name,daily in zip(("all","nonGAL","5 km"),all_days):
        print("original",name,"cells dates gain",sum(map(len,daily.values())),len(daily),
              fmean(map(fmean,daily.values())))



original(parse(Path(sys.argv[1])))
