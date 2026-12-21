"""Alternative calculation of quarter masses and predictor/response contrasts."""
from fractions import Fraction as F
from math import log
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import screen


def exact(q):
    g = q["g"]
    bins = [F(0)]*4
    for index,duration in enumerate(g):
        start,end = F(index,len(g)),F(index+1,len(g))
        for k in range(4):
            width = max(F(0),min(end,F(k+1,4))-max(start,F(k,4)))
            bins[k] += width*len(g)*duration/sum(g)
    assert sum(bins)==1
    return bins


def verify(p,a,b,activity,hz,table):
    base,pairs = screen.contrasts(p,a,b,activity,hz,table)
    check,swap = screen.contrasts(p,a,p,activity,hz,table)
    assert base==check and [u for u,v in pairs]==[x for x,y in swap]
    p,a,b = map(exact,(p,a,b))
    np.testing.assert_allclose(base[21:29],list(map(float,p+a)),rtol=0,atol=1e-12)

    def norm(row):
        return [v/sum(row) for v in row] if sum(row) else [.25]*4

    def H(x):
        return sum(-v*log(v) for v in x if v)

    def number(x):
        return sum(i*v for i,v in enumerate(x))

    def median(x):
        rem = .5
        for i,y in enumerate(x):
            if rem<=y:
                return (i+rem/y)/4
            rem -= y

    def biggest(x):
        return max(abs(r-s) for r,s in zip(x,x[1:]))

    def similar(x):
        return -sum(abs(sum(x[:i])-sum(p[:i])) for i in range(1,4))

    def differences(x):
        return abs(x[3]-x[0])+abs(x[2]-x[1])

    def next_to(x):
        first,second = sorted(range(4),key=x.__getitem__,reverse=True)[:2]
        return abs(first-second)==1

    mass = list(map(norm,table.tolist()))
    w,r,e,c = [],[],[],[]
    for left,right in zip(mass,mass[1:]):
        # Signed transport across each boundary between adjacent bins.
        flux = [(hz[j]-hz[j-1])*(sum(left[:j])-sum(right[:j])) for j in range(1,len(hz))]
        pos = sum(x for x in flux if x>0)
        neg = -sum(x for x in flux if x<0)
        w.append(pos+neg)
        r.append(2*min(pos,neg))
        e.append(abs(H(left)-H(right)))
        c.append(pos-neg)
    w,r,e = map(norm,(w,r,e))
    other = [
        (number(w)-number(a),number(b)-number(p)),
        (sum(a[::3])-sum(w[::3]),sum(p[::3])-sum(b[::3])),
        (sum(a[::2])-sum(w[::2]),sum(p[::2])-sum(b[::2])),
        (H(a)-H(w),H(p)-H(b)),
        (w.index(min(w))-a.index(min(a)),b.index(min(b))-p.index(min(p))),
        (r[-1]-r[0],b[-1]-p[-1]-b[0]+p[0]),
        (biggest(r),biggest(b)-biggest(p)),
        (similar(r),similar(b)),
        (median(e)-median(a),median(b)-median(p)),
        (-differences(e),differences(p)-differences(b)),
        (next_to(e),next_to(b)),
        (sum(c[:2])*sum(c[2:])<0,(sum(p[:2])-sum(p[2:]))*(sum(b[:2])-sum(b[2:]))<0),
        (c[2]-c[1],b[2]-p[2]-b[1]+p[1])]
    np.testing.assert_allclose(np.array(pairs,float),np.array(other,float),rtol=0,atol=1e-10)


def main(root):
    f,tables=screen.spectra(root)
    n=0
    for day,tag,p,a,b,activity in screen.triples(root):
        key=a["codaNUM2018"]
        if key in tables:
            verify(p,a,b,activity,f,tables[key])
            n += 1
    print(n,"cases,",n*13,"cue and outcome pairs checked")


if __name__=="__main__":
    main(Path(sys.argv[1]))
