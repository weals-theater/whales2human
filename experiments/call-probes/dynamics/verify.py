"""Recompute all targets with scalar arithmetic and reversed pitch."""
from itertools import pairwise
from math import copysign, fsum, hypot, log, sin
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import screen


def dot(a,b):
    return fsum(x*y for x,y in zip(a,b))


def magcos(a,b):
    denom=hypot(*a)*hypot(*b)
    return abs(dot(a,b))/denom if denom else 0.


def relative(v):
    total=fsum(v)
    return [u/total if total else 0. for u in v]


def slope(d,s):
    return dot(d,s)/dot(s,s) if any(s) else 0.


def marginal(weights):
    return -fsum(x*log(x) for x in weights if x)


def summary(pressure,pitch):
    d=[float(b)-float(a) for a,b in pairwise(pressure[::10])]
    s=[fsum(sin(z) for z in pitch[j+1:j+11])/10 for j in range(0,60,10)]
    D,S=list(map(abs,d)),list(map(abs,s))
    p,q=relative(D),relative(S)
    low,high=S.index(min(S)),S.index(max(S))
    polarity=sum(copysign(1,x*y) for x,y in zip(d,s) if x*y)
    concordant=sum((a-b)*(u-v)>0 for (a,b),(u,v) in zip(pairwise(D),pairwise(S)))
    opposed=sum(a*b<0 and u*v>0 for (a,b),(u,v) in zip(pairwise(d),pairwise(s)))
    a,b=slope(d[:3],s[:3]),slope(d[3:],s[3:])
    two=lambda x: set(sorted(range(6),key=x.__getitem__)[:2])
    return [abs(polarity)/6,dot(p,range(1,7))-dot(q,range(1,7)),concordant/5,p[low],
            q[high]-p[high],magcos(d,s)**2,marginal(p)-marginal(q),opposed/5,
            -abs(a-b)/(abs(a)+abs(b)) if a or b else 0.,
            magcos(d[1:],s[:-1])-magcos(d[:-1],s[1:]),
            max(fsum(p[:i])-fsum(q[:i]) for i in range(1,6)),
            len(two(D)&two(S))/2]


if __name__=="__main__":
    rows=[]
    for day,prev,other,raw in screen.cases(*sys.argv[1:]):
        for i in (60,121):
            p,t=raw[:2,i:i+61]
            primary=screen.features(p,t)[0]
            reversed_pitch=screen.features(p,-t)[0]
            np.testing.assert_allclose(primary,reversed_pitch,atol=1e-10,rtol=0)
            second=summary(p,t)
            np.testing.assert_allclose(primary,second,atol=1e-10,rtol=0)
            rows.append(abs(np.subtract(primary,second)))
    print("windows",len(rows),"outcomes",np.size(rows),"maximum difference",np.max(rows))
