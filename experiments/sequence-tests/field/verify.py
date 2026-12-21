"""Reconstruct the three Mediterranean screening candidates independently."""
from collections import defaultdict
from csv import reader
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
from math import log
from pathlib import Path
from statistics import fmean
import sys

src = Path(sys.argv[1])/"data_MedSpermWhales_AnalysedCodas.csv"
assert sha256(src.read_bytes()).hexdigest() == "67148f6eed6d8373755eabe9409941e4fc033d34c365949d3a77897f5ebe2d71"
marks, cells = [],defaultdict(list)
with src.open() as stream:
    table = reader(stream)
    next(table)
    for x in table:
        if x[4] != "4":
            continue
        a,b,c = map(Decimal,x[6:9])
        if min(a,b,c)<=0:
            continue
        key = int(x[15]),x[3],tuple(map(int,x[16:18])),x[1]
        t = int(x[22])
        marks.append((key,t,(log(a),log(b),log(c)),int(b>a)-int(a>b)))
        cells[key,t].append((a,a+b,a+b+c))


def report(label,values,reference):
    count = len(values)
    for size in [4,3,1]:
        g = defaultdict(list)
        for key,a,b in values:
            g[key[:size]].append((a,b))
        values = [(k,fmean(a for a,b in v),fmean(b for a,b in v)) for k,v in g.items()]
    x,y = (fmean(r[i] for r in values) for i in [1,2])
    print(label,count,len(values),x,y)
    n,p,q = reference
    assert n == count and abs(x-p)<5.1e-8 and abs(y-q)<5.1e-8


def mid(rows):
    def one(q):
        v = sorted(q)
        n = len(v)
        return (v[(n-1)//2]+v[n//2])/2
    return list(map(one,zip(*rows)))


def nearest(g,centers):
    return min((sum((a-b)**2 for a,b in zip(g,profile)),key)
               for key,profile in centers.items())[1]


def vote(y,d):
    return .5 if d==0 else int(y*d>0)


timing = []
for (key,t),triples in cells.items():
    if len(triples)<2:
        continue
    diffs = [tuple(abs(a-b) for a,b in zip(u,v)) for u,v in combinations(triples,2)]
    timing.append((key,fmean((x+z)/2 for x,y,z in diffs),fmean(y for x,y,z in diffs)))
report("tick-lock", timing, (497,.0358543,.0291813))

direction, regular = [],[]
for year,region in sorted(set(key[:2] for key,*_ in marks)):
    signs = defaultdict(list)
    files = defaultdict(lambda:defaultdict(list))
    for key,t,g,y in marks:
        if key[0]!=year and key[1]!=region:
            files[t][key].append(g)
            if y:
                signs[t].append(y)
    both = sum(sum(v) for v in signs.values())
    alternatives = sum(len(v)>=5 for v in signs.values())
    even,heavy = {},{}
    for t,parts in files.items():
        seq = [row for v in parts.values() for row in v]
        if len(seq)>=5:
            even[t] = mid([mid(v) for v in parts.values()])
            heavy[t] = mid(seq)
    for key,t,g,y in marks:
        if key[:2]!=(year,region):
            continue
        if y and len(signs[t])>=5 and alternatives>=2:
            direction.append((key,vote(y,sum(signs[t])),vote(y,both)))
        if t in even and len(even)>=2:
            regular.append((key,int(nearest(g,even)==t),int(nearest(g,heavy)==t)))
report("skew-sign",direction,(3509,.6000119,.4181768))
report("file-vote",regular,(3528,.6147075,.5991839))
