"""Independently reconstruct the six-mark dropout problem from the two releases."""
import csv
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
import math
from pathlib import Path
from statistics import mean, median
import sys


def read(path, pin, n=6):
    if sha256(path.read_bytes()).hexdigest() != pin:
        raise ValueError(path)
    with path.open(encoding='utf-8-sig') as f:
        for i, r in enumerate(csv.DictReader(f),1):
            if int(r['nClicks'])!=n:
                continue
            t = [Fraction(0)]
            for j in range(1,n):
                t.append(t[-1] + Fraction(r[f'ICI{j}'] or '0'))
            if all(v-u>=Fraction(1,100) for u,v in zip(t,t[1:])):
                yield i,r,t


def reduce(t,j):
    marks = t[:j]+t[j+1:]
    return tuple(v-u for u,v in zip(marks,marks[1:]))


def vector(g):
    return tuple(math.log(x)-math.log(sum(g)) for x in g)


def independent(root,corrected):
    history = list(read(root/'S01/DominicaCodas.csv',
        '53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45'))
    rows = [(i,r,t) for i,r,t in read(root/'S19A/retag.csv',
        '17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856')
            if Fraction(r['Focal'] or 0) == 1]
    if corrected:
        history = [(i,r,t) for i,r,t in history if 2005<=int(r['Date'][-4:])<=2012]
    allowed = {'sw061b','sw078a','sw085a','sw090a','sw091a','sw097a','sw100a','sw103a',
               'sw106a','sw114a','sw115b','sw119a'}
    def overlap(i,r,t):
        for l,other,u in rows:
            if other['Tag'][:5]==r['Tag'][:5] and other['Tag']!=r['Tag']:
                offsets = [v-w for v,w in zip(t,u)]
                if all(abs(a-b) <= Fraction(1,500) for a,b in zip(offsets,offsets[1:])):
                    return True
        return False
    test = [(r['Tag'],i,t) for i,r,t in rows if r['Tag'] in allowed and r['Whale']=='1'
            and not overlap(i,r,t)]
    print('library rows, dates, test rows',len(history),len(set(r['Date'] for i,r,t in history)),len(test))
    library = [(j,vector(reduce(t,j))) for i,r,t in history for j in range(1,5)]
    scores = defaultdict(list)
    for tag,i,t in test:
        for j in range(1,5):
            x = reduce(t,j)
            query = vector(x)
            ranks = sorted([(math.dist(query,v),slot) for slot,v in library])
            choices = {slot for d,slot in ranks if d==ranks[0][0]}
            shape = Fraction(int(j in choices),len(choices))
            largest = Fraction(int(x[j-1]==max(x)),x.count(max(x)))
            scores[tag].append((shape,largest))
    def avg(dates,col):
        return mean(mean(v[col] for v in scores[d]) for d in dates)
    for d in sorted(scores):
        print(d,len(scores[d]),avg([d],0),avg([d],1))
    pooled = [sum(v[col] for group in scores.values() for v in group) for col in range(2)]
    print('pooled correct',*pooled,'of',sum(map(len,scores.values())))
    print('average across dates',avg(scores,0),avg(scores,1))
    leave = [avg(set(scores)-{d},0)-avg(set(scores)-{d},1) for d in scores]
    print('omit ranges',float(min(leave)),float(max(leave)))
    assert len(history)==(291 if corrected else 414) and len(test)==46 and len(scores)==6
    assert pooled[0]==(174 if corrected else 184) and abs(float(avg(scores,1))-.85430108)<1e-8


def clock(root):
    allowed = {'sw061b','sw078a','sw085a','sw090a','sw091a','sw097a','sw100a','sw103a',
               'sw106a','sw114a','sw115b','sw119a'}
    def point(t):
        return tuple(math.log(float((b-a)/t[-1])) for a,b in zip(t,t[1:]))
    history = [(point(t),t[-1]) for i,r,t in read(root/'S01/DominicaCodas.csv',
        '53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45',5)
        if 2005<=int(r['Date'][-4:])<=2012]
    calls = defaultdict(list)
    for i,r,t in read(root/'S19A/retag.csv',
            '17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856',5):
        if r['Focal']=='1.0':
            calls[r['Tag'][:5]].append((r['Tag'],r['Whale'],t))
    ratios = defaultdict(list)
    for seq in calls.values():
        for tag,role,t in seq:
            if tag not in allowed or role!='1':
                continue
            def same(u):
                return all(abs((b-a)-(v-w))<=Fraction(1,500) for a,b,v,w in zip(t,t[1:],u[1:],u))
            if any(tag!=q and same(h) for q,s,h in seq):
                continue
            x = point(t)
            local = sorted(history,key=lambda v:math.dist(v[0],x))[:24]
            ratios[tag].append(t[-1]/median(v[1] for v in local))
    assert len(history)==3390 and sum(map(len,ratios.values()))==817
    def level(v):
        return -1 if v<Fraction(975,1000) else 1 if v>Fraction(1025,1000) else 0
    counts = [sum(level(median(a)*Fraction(b,100))==j for a in ratios.values())
              for b,j in ((95,-1),(100,0),(105,1))]
    print('corrected clock outcomes',counts)
    assert counts==[7,4,7]


if __name__=='__main__':
    for mode in [False,True]:
        print('corrected split',mode)
        independent(Path(sys.argv[1]),mode)
    clock(Path(sys.argv[1]))
