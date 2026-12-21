"""Check all magnetic outcomes with chord lengths and scalar products."""
from itertools import pairwise, product
from math import asin, dist, fsum, hypot
from pathlib import Path
from statistics import correlation
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import screen


def unit(v):
    z=hypot(*v)
    return tuple(x/z if z else 0. for x in v)


def subtract(a,b):
    return tuple(x-y for x,y in zip(a,b))


def normal(a,b):
    x,y,z=a
    u,v,w=b
    return unit((y*w-z*v,z*u-x*w,x*v-y*u))


def arc(a,b):
    return 2*asin(min(1.,dist(a,b)/2))


def dot(a,b):
    return fsum(x*y for x,y in zip(a,b))


def corr(x,y):
    return correlation(x,y) if len(set(x))>1 and len(set(y))>1 else 0.


def variance(points):
    return fsum(dist(a,b)**2 for a,b in product(points,points))/(2*len(points))


def summary(seq,p):
    v=list(map(unit,seq))
    n=normal(v[0],v[-1])
    h=[dot(q,n) for q in v[1:-1]]
    d=[arc(q,v[0]) for q in v]
    near=[i for i,q in enumerate(d) if q<max(d)/2]
    a=normal(v[0],v[30])
    b=normal(v[30],v[-1])
    total=variance(v[1:])
    within=fsum(variance(v[i+1:i+11]) for i in range(0,60,10))
    step=[arc(x,y) for x,y in pairwise(v)]
    whole=[arc(x,y) for x,y in pairwise(v[::10])]
    dp=[abs(float(y)-float(x)) for x,y in pairwise(p[::10])]
    excess=[fsum(step[10*i:10*i+10])-val for i,val in enumerate(whole)]
    return [-fsum(map(abs,h))/59,sum(t>d[-1] for t in d[1:-1])/59,
            (max(near)-min(near))/60 if near else 0,
            sum(x*y<0 for x,y in pairwise(h))/58,
            corr(d,range(len(v)))**2,1-abs(dot(a,b)) if any(a) and any(b) else 0,
            within/total if total else 0,
            -dot(unit(subtract(v[10],v[0])),unit(subtract(v[60],v[50]))),
            corr(whole,dp),max(excess),corr(step[:30],step[30:]),
            min(arc(x,y) for x,y in product(v[:11],v[-11:]))]


if __name__=="__main__":
    rows=[]
    for day,prev,other,raw,m in screen.cases(*sys.argv[1:]):
        for i in (0,61):
            q=m[i:i+61]
            p=raw[0,60+i:121+i]
            calculated=summary(q,p)
            primary=screen.features(q,p)[0]
            np.testing.assert_allclose(primary,calculated,atol=1e-9,rtol=0)
            rows.append(abs(np.subtract(primary,calculated)))
    print("windows",len(rows),"outcomes",np.size(rows),"maximum difference",np.max(rows))
