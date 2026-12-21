"""Exploratory #429 review. Usage as for near.py. See recount-plan.md."""
from pathlib import Path
import sys
import runpy
from collections import Counter
from fractions import Fraction as F
from itertools import product
import numpy as np
from scipy.spatial.transform import Rotation

N = runpy.run_path(str(Path(__file__).with_name('near.py')))


def scores(x, pitch):
    # Windows, each sampled from -5 to 8 s inclusive.
    rows = len(x)
    postures = x[:, :, [2, 1, 3]].copy()
    postures[:, :, 1] *= pitch
    R = Rotation.from_euler('ZYX', postures.reshape(-1, 3))
    def arc(a, b):
        return R[a::131].inv() * R[b::131]
    def motion(a,b):
        diff = np.diff(x[:, a:b+1, 4:],axis=1)
        v = np.square(diff).sum(2).mean(1)
        path = np.rad2deg(arc(a,b).magnitude())
        return np.log(np.maximum(v,1e-12))*.5, np.log1p(path*10/(b-a))
    baseline = np.mean([motion(j,j+10) for j in range(0,50,10)],0)
    output = np.stack([motion(j,j+20)-baseline for j in range(50,130,20)],1).reshape(8,rows)
    p = x[:,:,0]
    speed = (p[:,130]-p[:,50])/8 - (p[:,50]-p[:,0])/5
    q = arc(50,130).as_quat()
    twist = 2*np.arctan2(abs(q[:,0]),abs(q[:,3]))
    swing = 2*np.arctan2(np.linalg.norm(q[:,1:3],axis=1), np.linalg.norm(q[:,[0,3]],axis=1))
    return np.vstack([output,speed,np.rad2deg(postures[:,130,1]-postures[:,50,1])*(-pitch),
                      np.log1p(np.rad2deg(swing)),np.log1p(np.rad2deg(twist))])


def halves(a):
    return (a[:,0,None]>a[:,1:]).astype(int)+(a[:,0,None]>=a[:,1:]).astype(int)


def rank(v, exact=False):
    n = v.shape[1]
    dev = abs(v-np.median(v,1,keepdims=True))
    h = halves(dev)
    v0 = h.copy()
    central = np.zeros_like(h,dtype=bool)
    if n%2 == 0:
        a,b = np.sort(v,1)[:,n//2-1:n//2+1].T
        middle = (v==a[:,None])|(v==b[:,None])
        central = middle[:,0,None]&middle[:,1:]
        h[central] = 1
    # Check all rounded inputs with rational arithmetic on the stored binary values.
    if exact:
        for i,x in enumerate(v):
            t = sorted(map(F,x))
            median2 = t[n//2]+t[(n-1)//2]
            ds = [abs(2*F(z)-median2) for z in x]
            hh = [int(d<ds[0])+int(d<=ds[0]) for d in ds[1:]]
            assert np.array_equal(h[i],hh)
    def centered(odd):
        return (np.vstack((halves(v),odd))-1).sum(1)*(840//(n-1))
    return np.stack([centered(v0),centered(h)]), np.argwhere(v0!=h)


def run(table,root,pins):
    files,events = N['inputs'](table,root,pins)
    sets = {q:[] for q in (3,8,13)}
    for path in files:
        tag = path.name[5:9]
        x,ok = N['traces'](path,tag)
        rec = sorted(events[tag])
        for q in sets:
            for t,row,_,off in N['allocate'](tag,rec,q,x,ok):
                w=np.array([x[i-130:i+81] for i in [int((t+k)*10) for k in [0]+off]])
                sets[q].append((path.name[2:8],row,off,w,any(t<m[0]<=t+8 for m in rec)))
    for q, groups in sets.items():
        dates = sorted({s[0] for s in groups})
        signs = np.asarray(list(product((-1,1),repeat=len(dates))))
        for when,start in [('before',0),('after',80)]:
            for pitch in (-1,1):
                totals=np.zeros((2,len(dates),24),dtype=int)
                ratios=[]
                ties=Counter()
                sample=None
                for day,row,off,w,more in groups:
                    measures=scores(w[:,start:start+131],pitch)
                    z,flips=rank(measures,True)
                    totals[:,dates.index(day)] += z
                    ratios.append((z[1,11]/1680+.5,more))
                    ties[day]+=len(flips)
                    if len(flips) and sample is None:
                        i,j=flips[0]
                        sample=(int(row),int(i+1),off[j],measures[i].tolist())
                print(q,when,pitch,'n',len(groups),'roll',round(np.mean([a for a,b in ratios]),9),
                      'exchange n, roll',sum(b for a,b in ratios),round(np.mean([a for a,b in ratios if b]),9))
                for kind,s in zip(('float','central'),totals):
                    raw=s.sum(0)
                    limit=abs(raw).max()
                    flips=(np.abs(signs@s).max(axis=1)>=limit).sum()
                    print(kind,'lead',abs(raw).argmax()+1,'tail',flips,len(signs),flips/len(signs))
                print('broken ties',sum(ties.values()),'first row, measure, offset, values',sample)
                if (q,when,pitch)==(8,'after',-1):
                    print('by date',sorted(ties.items()))
if __name__=='__main__':
    run(*map(Path,sys.argv[1:]))
