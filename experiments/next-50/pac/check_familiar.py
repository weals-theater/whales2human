"""Independent photo linkage and tie-aware rank correlation by calendar group."""
from collections import Counter,defaultdict
import csv
from datetime import datetime
from fractions import Fraction
from hashlib import sha256
from math import prod
from pathlib import Path
from statistics import correlation,fmean
import sys


def verify(path,digest):
    if sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError(path)


def ranks(sequence):
    return [sum((u<x)+(u<=x) for u in sequence) for x in sequence]


source = Path(sys.argv[1])
context = Path(sys.argv[2])/"daily.csv"
verify(source,"96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf")
verify(context,"012903394c1c295b3ac0057cdbd06cd655aac74b289592f0a533c2d9d0c208b7")
photo = {}
with context.open() as f:
    for row in csv.DictReader(f):
        if row["ppi_history"]:
            photo[row["date"],row["clan"]] = Fraction(row["ppi_history"])
days = defaultdict(Counter)
with source.open(encoding="utf-8-sig") as f:
    rows = csv.reader(f)
    next(rows)
    for row in rows:
        key = row[6],row[0]
        if key not in photo or row[4]!="GAL" or row[2] in ("","#N/A"):
            continue
        if int(row[10])>=3 and min(map(Fraction,row[12:14]))>0:
            days[key][row[2]] += 1
groups = defaultdict(list)
for (d,c),x in sorted(days.items()):
    if x.total()>=10:
        groups[d[:4],c].append((d,photo[d,c],x))

for cap in (False,True):
    scores, size = [],0
    for group,dates in groups.items():
        if len(dates)<4:
            continue
        observed,known = [],[]
        for (_,_,old),(day,ppi,new) in zip(dates,dates[1:]):
            known.append(ppi)
            k = old.total()
            def hit(name):
                if not cap:
                    return int(old[name]>0)
                if k-old[name]<10:
                    return Fraction(1)
                return 1-prod(Fraction(k-old[name]-j,k-j) for j in range(10))
            observed.append(sum(Fraction(n,new.total())*hit(name) for name,n in new.items()))
        if len(set(known))>1 and len(set(observed))>1:
            size += len(observed)
            scores.append(correlation(ranks(known),ranks(observed)))
    print("cap",cap,"dates groups rho",size,len(scores),fmean(scores))
