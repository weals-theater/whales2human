"""Recheck phase decisions with integer ticks and no fractional clocks."""
from collections import Counter
from itertools import accumulate
from math import log,pi,sin
from pathlib import Path
from statistics import median
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import screen


def targets(p,b):
    g=list(p.gaps)
    t=b.start-p.end
    t2=t+b.gaps[0]
    t3=t2+b.gaps[1]
    n=len(g)
    G=sorted(g)
    twice_m=G[(n-1)//2]+G[n//2]
    h=sum(g[:2])
    d=sum(g)
    def beat(v,q,k=1):
        return (2*v*k+q)//(2*q)
    def delta(v,q,k=1):
        return v*k-q*beat(v,q,k)
    def error(q,k=1):
        return abs(delta(t,q,k))/q
    def template(row):
        length=sum(row)
        block=(t//length)*length
        ticks=list(accumulate(row,initial=block))
        return min(abs(x-t) for x in ticks)*len(row)/length
    m=error(twice_m,2)
    u=error(d,n)
    end=error(g[-1])
    marks=list(accumulate(g,initial=0))
    i=g.index(max(g))
    v=[delta(x,twice_m,2) for x in (t,t2,t3)]
    return [-end,-m,abs(delta(t-g[0],d))<abs(delta(t,d)),
            sin(2*pi*(t%g[0])/g[0]),error(h,2)-template(g[:2]),
            u-template(g),u<end,marks[i]<t%d<marks[i+1],error(h,2)-abs(delta(t2,h,2))/h,
            all(z<0 for z in v) or all(z>0 for z in v),beat(t3,d,n)==beat(t,d,n)+2,u-m]


def features(p,a,d):
    g=p.gaps
    scale=sum(a.gaps)/sum(d.gaps)
    x=[v*scale for v in d.gaps]
    m=median(x)
    t=sum(x[:2])*len(g)/sum(g)
    phases=[v/sum(g) for v in accumulate(g[:-1])]
    diffs=[min(abs(q/sum(x)-f) for f in phases) for q in accumulate(x[:-1])]
    return [-abs(log(x[-1]/g[-1])),
            -median(abs(1-v/m) for v in x),
            -abs(x[0]/sum(x)-g[0]/sum(g)),
            log(x[1])-log(x[0]),
            -abs(1/(1+x[1]/x[0])-1/(1+g[1]/g[0])),
            -np.mean(diffs),abs(log(x[-1]/np.mean(x))),max(x)/sum(x),
            abs(log(x[1]/x[0]))-abs(log(x[-1]/x[-2])),
            -max(abs(log(v/median(g))) for v in x[:2]),
            -abs(t-round(t)),abs(log(np.mean(x)/m))]


def compare(x,y):
    np.testing.assert_allclose(np.asarray(x,float),np.asarray(y,float),rtol=0,atol=1e-11)


def main(root):
    tests=0
    changes=Counter()
    for day,group in screen.read(root).items():
        cases=screen.triples(group)
        if len(cases)<2:
            continue
        for p,a,b in cases:
            tests+=1
            compare(screen.outcomes(p,b),targets(p,b))
            original=screen.cues(p,a,a)
            diff=set()
            for _,other,_ in cases:
                got=screen.cues(p,a,other)
                compare(got,features(p,a,other))
                diff.update(i for i,(v,w) in enumerate(zip(got,original)) if abs(float(v-w))>1e-12)
            changes.update(diff)
    print(tests,"triples",tests*12,"targets")
    print("switchable",[changes[i] for i in range(12)])


if __name__=="__main__":
    main(Path(sys.argv[1]))
