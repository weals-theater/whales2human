"""Cross-check B pulse targets in decimal and spectral cues by scalar sums."""
from decimal import Decimal as D
from math import fsum, log, sqrt
from pathlib import Path
from statistics import median
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import screen


def pulses(row):
    return tuple(D(row[k] or "0") for k in ("IPI1","IPI2","IPI3"))


def targets(p,a,b):
    u,v,w = b
    x,y,z = p
    def excess(row):
        i,j,k = row
        return 2*max(0,j-max(i,k),min(i,k)-j)
    return [abs(median(p)-median(b)),
            (max(b)+min(p))-(min(b)+max(p)),
            (w-z)-(u-x),
            (v-u)-(w-v)-(y-x)+(z-y),
            v in (u,w),
            not min(u,w)<=v<=max(u,w),
            abs(median(a)-median(p))-abs(median(a)-median(b)),
            -abs(z-u),
            len(set(b))==2 and u==w,
            (x<z and u<w) or (x>z and u>w),
            abs(v-w)-abs(u-v),
            min(b)<min(p)<=max(p)<max(b),
            excess(b)-excess(p)]


def cues(freq,v):
    q = [list(x/sum(row) for x in row) for row in v.tolist()]
    h = [-fsum(u*log(u) for u in row if u>0) for row in q]
    f = [fsum(abs(y-x) for x,y in zip(row,row[1:])) for row in q]
    u = [1-fsum(x for k,x in zip(freq,row) if k<6) for row in q]
    c = [fsum(x*k for x,k in zip(row,freq)) for row in q]
    l = [max(row) for row in q]
    def dh(i,j):
        return fsum((sqrt(a)-sqrt(b))**2 for a,b in zip(q[i],q[j]))/2
    return [dh(0,4),f[-1]-f[0],sum(u[3:])-sum(u[:2]),(h[2]-h[1])+(h[2]-h[3]),
            min(l),not min(c[1],c[3])<=c[2]<=max(c[1],c[3]),
            fsum(x*x/2 for row in q[3:] for x in row),f[3]-f[4],dh(0,2)-dh(0,4),
            min(h)-max(h),(3*(u[1]+u[3])-2*(u[0]+u[2]+u[4]))/6,
            max(x-l[4] for x in l[:4]),dh(2,3)+dh(3,4)-dh(2,4)]


def main(root):
    freq,tables = screen.spectra(root)
    n=0
    for day,tag,p,a,b,activity in screen.triples(root):
        key=a["codaNUM2018"]
        arrays = list(map(pulses,(p,a,b)))
        if key not in tables or not all(1<=u<=10 for row in arrays for u in row):
            print("excluded",day,[q["row"] for q in (p,a,b)])
            continue
        v=tables[key]
        base,pairs = screen.contrasts(p,a,b,activity,freq,v)
        other,swap = screen.contrasts(p,a,p,activity,freq,v)
        assert base==other and [x for x,y in pairs]==[u for u,z in swap]
        assert len(base)==37
        actual = np.array(pairs,float).T
        expected = np.array([cues(freq,v),targets(*arrays)],float)
        np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-12)
        n+=1
    print(n,"cases,",n*13,"cue and outcome pairs checked")


if __name__=="__main__":
    main(Path(sys.argv[1]))
