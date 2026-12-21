"""Audit S160W placements, counting resolution and relative clock recovery."""
import sys
from pathlib import Path
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import csr_matrix, eye, hstack

sys.path.insert(0, str(Path(__file__).resolve().parent))
from data33 import nw


def cap(a, b):
    # One event per elementary interval is sufficient for binary data.
    t, y = np.vstack([a, b])[:, [0, 3]].T
    edges = np.unique(np.r_[t, t+600])
    t, y = t[np.isfinite(y)], y[np.isfinite(y)]
    assert set(y) <= {0., 1.}
    n = len(edges)-1
    ii, jj = [], []
    for i, (l, r) in enumerate(zip(np.searchsorted(edges, t), np.searchsorted(edges, t+600))):
        assert r-l <= 2
        ii.extend([i]*(r-l))
        jj.extend(range(l, r))
    M = csr_matrix((np.ones(len(ii)), (ii, jj)), shape=(len(y), n))
    cost = np.r_[np.zeros(n), np.ones(len(y))]
    C = hstack([M, -eye(len(y))]).tocsr()
    lower = hstack([M, csr_matrix((len(y),len(y)))]).tocsr()
    result = milp(cost, integrality=1, bounds=Bounds(0, np.r_[np.ones(n), y]),
                  constraints=[LinearConstraint(lower, lb=y), LinearConstraint(C, ub=y)],
                  options={"mip_rel_gap": 0.0})
    if result.status == 2:
        print("buzz-cap unconstrained contradiction")
        return
    if not result.success:
        raise ValueError(result.message)
    counts = M @ np.rint(result.x[:n])
    assert np.all((counts>0)==y) and abs(result.fun-(counts>1).sum())<1e-8
    print("buzz-cap", len(y), "known", int(y.sum()), "positive, overloaded", int(round(result.fun)))


def maxmatch(a, b, shift):
    # Earliest possible matching is optimal for two sorted grids of equal-length bins.
    x, y = (np.repeat(s[:,0],s[:,4].astype(int)) for s in (a,b))
    y += shift*10
    i = j = m = 0
    while i<len(x) and j<len(y):
        if x[i]+600 <= y[j]:
            i+=1
        elif y[j]+600 <= x[i]:
            j+=1
        else:
            i+=1
            j+=1
            m+=1
    idx = abs(a[:,0,None]-b[:,0]-shift*10).argmin(axis=1)
    assert len(set(idx))==len(idx)
    near = int(np.minimum(a[:,4],b[idx,4]).sum())
    print("stroke-retain", shift, len(x), len(y), "common", m, "nearest", near,
          "fractions", round(2*m/(len(x)+len(y)),7),round(2*near/(len(x)+len(y)),7))


def clock(a,b,left,right):
    scores = []
    for start in np.arange(left+6000,right-24000+1,18000):
        A = a[(a[:,0]>=start)&(a[:,0]<start+18000)]
        nearest = abs(A[:,0,None]-b[:,0]).argmin(axis=1)
        shifted = nearest[None,:]+np.arange(-10,11)[:,None]
        if shifted.min()<0 or shifted.max()>=len(b) or len(A)!=30:
            continue
        B=b[shifted]
        if not np.isfinite(B[:,:,[1,3]]).all() or not np.isfinite(A[:,[1,3]]).all():
            continue
        counts = (B[:,:,3] == A[:,3]).sum(axis=1)
        depth = -np.median(abs(B[:,:,1]-A[:,1]),axis=1)
        scores.append([float(q[10]==max(q))/(q==max(q)).sum() for q in [counts,depth]])
    print("clock-race", len(scores), "sum and mean for flags/depth",
          np.sum(scores,axis=0),np.mean(scores,axis=0))


for name in ("248","250"):
    a,b=(nw[name+z] for z in "ab")
    left=max(a[0,0],b[0,0])
    right=min(a[-1,0],b[-1,0])+600
    print("whale",name)
    clock(a,b,left,right)
    x,y=(s[(s[:,0]>=left)&(s[:,0]+600<=right)] for s in (a,b))
    cap(x,y)
    for trim in [0,1]:
        print("trim",trim)
        for shift in [0,-1,1]:
            maxmatch(x[trim:len(x)-trim],y[trim:len(y)-trim],shift)
