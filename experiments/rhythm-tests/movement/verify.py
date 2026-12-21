"""Direct sums and axis invariance on shared windows."""
from itertools import pairwise,combinations
from math import fsum,sin,cos,tau,sqrt,log
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import screen


def powers(steps):
    bins=[]
    n=len(steps)
    for k in range(1,n//2+1):
        angles=[tau*j*k/n for j in range(n)]
        power=0.
        for axis in zip(*steps):
            a=fsum(x*cos(phi) for x,phi in zip(axis,angles))
            b=fsum(x*sin(phi) for x,phi in zip(axis,angles))
            power+=a*a+b*b
        bins.append(power if 2*k==n else 2*power)
    total=fsum(bins)
    return [p/total if total else 0. for p in bins]


def targets(values):
    diffs=[tuple(y-x for x,y in zip(a,b)) for a,b in pairwise(values)]
    p=powers(diffs)
    a,b=powers(diffs[:30]),powers(diffs[30:])
    center=lambda v: fsum((i+1)*5*x/len(v) for i,x in enumerate(v))
    mu=center(p)
    weighted=lambda fn: fsum(v*fn(k/6) for k,v in enumerate(p,1))
    same=sum((a[i]>a[j] and b[i]>b[j]) or (a[i]<a[j] and b[i]<b[j])
             for i,j in combinations(range(15),2))
    return [weighted(lambda x:x<=.5),weighted(lambda x:x>3),mu,
            sqrt(weighted(lambda x:(x-mu)**2)),
            fsum(sqrt(p[k-1]*p[2*k-1]) for k in range(1,16)),
            max(p),same/105,fsum(min(x,y) for x,y in zip(a,b)),center(a)-center(b),
            fsum(x for i,x in enumerate(p,1) if i%2==0),weighted(lambda x:abs(x-1)),
            fsum(abs(x-y) for x,y in pairwise(p))]


if __name__=="__main__":
    results=[]
    swap=np.array([[0.,0.,1.],[1.,0.,0.],[0.,-1.,0.]])
    for d,p,a,r,acc in screen.cases(*sys.argv[1:]):
        u,v,w=[log(t/screen.SEC) for t in a.gaps[:3]]
        U,V,W=[log(t/screen.SEC) for t in p.gaps[:3]]
        x,y,z=[log(s/t) for s,t in zip(a.gaps,p.gaps)][:3]
        span=lambda v:max(abs(s-t) for s,t in combinations(v,2))
        cue=[min(x,y),min(W,u)-w,y-z,span([u,v,w])-span([U,V,W]),
             -abs((y-x)-(z-y)),-span([x,y,z]),min(x-y,z-y),-max(abs(y),abs(z)),
             min(y-x,z-y),min(abs(y)-abs(x),abs(y)-abs(z)),min(x-y,x-z),
             max(abs(x-y),abs(y-z))]
        np.testing.assert_allclose(screen.design(p,a,r,acc)[2],cue,rtol=0.,atol=1e-10)
        for values in (acc[60:121],acc[121:]):
            a=screen.features(values)[0]
            b=screen.features(values@swap)[0]
            c=targets(values)
            np.testing.assert_allclose(a,b,rtol=0.,atol=1e-10)
            np.testing.assert_allclose(a,c,rtol=0.,atol=1e-10)
            results.append(abs(np.subtract(a,c)))
    print("windows",len(results),"outcomes",np.size(results),"maximum difference",np.max(results))
