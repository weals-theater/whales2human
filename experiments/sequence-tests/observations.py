"""Reproduce the T-789 date, recorder, conflict and invalidity filters."""
from collections import Counter
from contextlib import redirect_stdout
from hashlib import sha256
from math import log
from pathlib import Path
from statistics import median, fmean
import csv
import sys


class Shape:
    def __init__(self, row, sec):
        self.x,self.y,self.z = [log(row.steps[j]/sec) for j in (0,1,-1)]
        self.h = self.y-self.x
        self.m = (self.y+self.x)/2
        self.n = len(row.steps)+1
        self.duration = (row.end-row.start)/sec
        self.triple = sum(row.steps[:2])/sec
        self.tail = 1-self.triple/self.duration


def returns(past, incoming, back, sec):
    p,a,b = [Shape(r,sec) for r in (past,incoming,back)]
    base = [p.x,p.y,p.z,log(p.duration),log(p.n),log(a.duration),log(a.n),
            log((incoming.start-past.start)/sec), log((incoming.end-past.end)/sec)]
    low,high = sorted([p.x,p.y])
    def change(v):
        return abs(v.x-p.x)-abs(v.y-p.y)
    cues = [a.h, abs(a.h), -a.h*p.h, a.z-a.m, -abs(a.h+p.h),
            -abs(a.m-p.m), a.tail, -abs(a.m-p.m), change(a),
            min(p.x-a.x,p.y-a.y), abs(a.z-a.m), a.m-a.z,
            -abs(a.h),-abs(a.z-a.y),p.m-a.m]
    goals = [back.steps[1]/sum(back.steps[:2]),abs(b.h), b.h*p.h<0,
             min(b.x,b.y)>high,abs(b.h-p.h)-abs(b.h+p.h),
             -abs(log(b.triple/p.triple)), b.tail-p.tail,
             (b.x-p.m)*(b.y-p.m)<0,change(b), b.x<p.x and b.y<p.y,
             abs(b.z-b.m),log((back.start-incoming.end)/sec),
             low<=min(b.x,b.y) and max(b.x,b.y)<=high,b.n==p.n,b.n==3]
    return past.day, past.rec, incoming.start, base,cues,goals


def pulses(r,raw,sec):
    values = [float(raw[f"IPI{i}"] or 0) for i in range(1,6)]
    if not all(1<=x<=10 for x in values):
        return
    a,b,c,d,e = values
    p = values[:4]
    mid = median(p)
    center = median(p[:3])
    midrange = (min(p)+max(p))/2
    u,v,w = [log(x/sec) for x in r.steps[:3]]
    base = p + [u,v,w]
    cues = [abs(d-c)-abs(b-a),min(a,b,c)-d,abs(d-center),-abs(c-d),
            w-min(u,v),-(b-a)*(c-b),-abs(a+d-b-c),abs(a-median((b,c,d))),
            min(b-a,c-b,d-c),abs(mid-midrange)]
    goals = [abs(e-d),min(a,b,c)<=e<=max(a,b,c),(e-center)*(d-center)>0,e==d,
             e>max(p),(e-d)*(d-c)<0,abs(e-d)-abs(e-fmean(p)),
             abs(e-mid)-abs(e-median((b,c,d))),e-mid,abs(e-midrange)-abs(e-mid)]
    return r.day,r.rec,r.start,base,cues,goals


def sample(name, retag, module):
    if sha256(module.read_bytes()).hexdigest() != "04376c59bcf4422521a37cc5819acb7557e9b125e398d1e88fc682881c0ffee8":
        raise ValueError("Check pinned quietjoin_transfer.py version")
    sys.path.insert(0, str(module.resolve().parent))
    import quietjoin_transfer as t
    with redirect_stdout(sys.stderr):
        recs, bad, _ = t.prepare(t.read(retag))
    with retag.open(encoding='utf-8-sig') as f:
        raw = dict(enumerate(csv.DictReader(f),2))
    rows = []
    counts = Counter()
    for rec,calls in sorted(recs.items()):
        calls = sorted(calls,key=lambda r:(r.start,r.row))
        if name=="pulses":
            for r in calls:
                if r.role!=1 or r.identity==9999 or r.row in bad or len(r.steps)<4:
                    counts["ineligible"]+=1
                    continue
                item = pulses(r,raw[r.row],t.SEC)
                if item:
                    rows.append(item)
                else:
                    counts["missing or outside range"]+=1
        elif name=="turns":
            for p,a,b in zip(calls,calls[1:],calls[2:]):
                if any(x.row in bad for x in (p,a,b)):
                    counts["veto"]+=1
                elif (p.role,a.role,b.role)!=(1,2,1) or p.identity!=b.identity or b.identity==9999:
                    counts["role"]+=1
                elif (p.end>=a.start or b.start-a.end<t.SEC//20
                      or max(a.start-p.start,b.start-a.start)>30*t.SEC):
                    counts["separation"]+=1
                else:
                    rows.append(returns(p,a,b,t.SEC))
        else:
            raise ValueError(name)
    sizes=Counter(r[0] for r in rows)
    out=[r for r in rows if sizes[r[0]]>1]
    print(name,counts,'eligible',len(rows),'singletons',len(rows)-len(out),file=sys.stderr)
    return sorted(out)
