"""Recalculate signed projections and distances, sharing the sample reader."""
from math import fsum, log, sqrt
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
import screen


def targets(p,a,b):
    # Gaussian integers. Products are exact below the mantissa limit.
    def vec(v):
        return complex(*v["g"][:2])
    o = vec(p)
    x,y,z = [complex(*a["g"][i:i+2]) for i in range(3)]
    S = sum(a["g"])
    g = vec(b)
    assert max(map(abs,(o,x,y,z,g))) < 2**25
    def proj(u,v):
        return u*v.conjugate()
    def norm(u):
        return proj(g-u,g-u).real
    gap = proj(g-x,z-x)
    m = (x+y+z)/3
    bound = sum(max(0,abs(t-l)+abs(t-h)-abs(h-l))/2
                for l,h,t in zip((x.real,x.imag),(z.real,z.imag),(g.real,g.imag)))
    lengths = abs(g-o)*abs(x-o)
    return [norm(x)<norm(o),norm(z)<norm(x),all(norm(y)<norm(c) for c in (x,z)),
            gap.real>proj(z-x,z-x).real,
            -abs(((g-x)/(z-x)).imag)*abs(z-x)/S if z!=x else 0,
            min((g-o).real*(z-o).real,(g-o).imag*(z-o).imag)>0,
            -min(abs(g-j) for j in (x,y,z))/S,
            gap.imag*proj(y-x,z-x).imag>0,
            bound/S,proj(g-o,x-o).real/lengths if lengths else 0,
            abs(abs(g-z)-abs(g-x))/S,-abs(g-m)/S,
            (g.real-g.imag)*(z.real-z.imag)>0]


def cues(freq,v):
    q = [list(x/fsum(row) for x in row) for row in v.tolist()]
    h = [-fsum(u*log(u) for u in row if u>0) for row in q]
    f = [fsum(abs(y-x) for x,y in zip(row,row[1:])) for row in q]
    u = [1-fsum(x for k,x in zip(freq,row) if k<6) for row in q]
    c = [fsum(x*k for x,k in zip(row,freq)) for row in q]
    l = [max(row) for row in q]
    def dh(i,j):
        return fsum((sqrt(a)-sqrt(b))**2 for a,b in zip(q[i],q[j]))/2
    r = [dh(i,i+1) for i in range(4)]
    power = [fsum(x**2 for x in row) for row in q]
    return [-dh(0,4),sum(r[:2])-sum(r[2:]),sum(r[1:3])-dh(1,3),
            c[-1]-c[0],dh(0,4)-sum(r),u[-1]-u[2],
            sum(l[4]-x for x in l[:4])/4,abs(h[2]-h[0]+h[2]-h[4]),
            max(u)-min(u),abs(f[1]-f[0])-abs(f[4]-f[3]),
            abs(power[-1]-power[0]),-sum(abs(y-x) for x,y in zip(h,h[1:])),
            r[-1]-r[-2]]


def main(root):
    freq,tables = screen.spectra(root)
    n=0
    for day,tag,p,a,b,activity in screen.triples(root):
        key=a["codaNUM2018"]
        if key not in tables:
            print("excluded",day,[q["row"] for q in (p,a,b)])
            continue
        v=tables[key]
        base,pairs = screen.contrasts(p,a,b,activity,freq,v)
        other,swap = screen.contrasts(p,a,p,activity,freq,v)
        assert base==other and [x for x,y,_ in pairs]==[u for u,z,_ in swap]
        assert len(base)==32
        actual = np.array(pairs,float).T
        expected = np.array([cues(freq,v),targets(p,a,b),targets(p,a,p)],float)
        np.testing.assert_allclose(actual,expected,rtol=0,atol=1e-12)
        n+=1
    print(n,"cases,",n*13,"cue, outcome and prior-value triples checked")


if __name__=="__main__":
    main(Path(sys.argv[1]))
