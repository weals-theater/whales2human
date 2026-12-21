"""Independent count-based reconstruction from the pinned S160W table."""
from pathlib import Path
import hashlib
import sys

import numpy as np
import rdata
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import maximum_flow


def minimum_overloads(a, b):
    """Binary mark variables live on elementary overlap cells.

    For equal-width staggered grids a covered bin spans at most two
    elementary intervals. At each right boundary close every count
    ending there. Keep only the last interval's occupancy in memory.
    """
    ends = {}
    breaks = set()
    for s in (a,b):
        for t, (_, mark) in s.items():
            breaks.update([t,t+600])
            if np.isfinite(mark):
                ends.setdefault(t+600,[]).append((t,int(mark)))
    times = sorted(breaks)
    states = {0:0}
    for i, right in enumerate(times[1:],1):
        best = {}
        for last, cost in states.items():
            for x in (0,1):
                value = cost
                for left, mark in ends.get(right,[]):
                    if times[i-1]==left:
                        n = x
                    else:
                        assert i>=2 and times[i-2]==left
                        n = x+last
                    if bool(n)!=bool(mark):
                        break
                    value += n>1
                else:
                    best[x] = min(best.get(x, 10**9),value)
        states = best
    if not states:
        raise ValueError("inconsistent even with multiple marks")
    return min(states.values())


def flow(a,b,shift):
    left = np.array(sorted(a))
    right = np.array(sorted(b))
    ia,ib = np.where(np.abs(left[:,None]-right[None,:]-10*shift)<600)
    sink = len(a)+len(b)+1
    capacities = [(0,i+1,int(a[t][0])) for i,t in enumerate(left)]
    capacities.extend((len(a)+i+1,sink,int(b[t][0])) for i,t in enumerate(right))
    capacities.extend((i+1,j+1+len(a),100000) for i,j in zip(ia,ib))
    i, j, values = zip(*capacities)
    graph = coo_matrix((values, (i,j)),shape=(sink+1,sink+1)).tocsr()
    return maximum_flow(graph,0,sink).flow_value


p = Path(sys.argv[1])/'new-days/data/S160W/Supplementary_data.Rdata'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='aba021b76f73f759ac98bc435e85faaca4320812a3526502917365b6cbdbd7b8'
m = rdata.read_rda(p)['mtab']
for key in ('248','250'):
    x,y=({round(10*r.datetime):(r.fluken,r.BUZZ_pres)
          for r in m[m.ind=='sw19_'+key+tag].itertuples()} for tag in 'ab')
    lo,hi = max(min(x),min(y)), min(max(x),max(y))
    a,b=({k:v for k,v in s.items() if lo <= k <= hi} for s in [x,y])
    print(key,'min overloaded',minimum_overloads(a,b), 'max flow no shift, minus, plus',
          [flow(a,b,z) for z in (0,-1,1)])
    if key=='250':
        # Each positive run bounded by zeros needs disjoint pairs
        # for an exact one-event cover. Odd runs each force one overlap.
        ordered=sorted(list(a.items())+list(b.items()))
        assert all(t2-t1<600 for (t1,_),(t2,_) in zip(ordered,ordered[1:]))
        assert all(t3-t1==600 for (t1,_),(t3,_) in zip(ordered,ordered[2:]))
        zeros=[i for i,(_,v) in enumerate(ordered) if not v[1]]
        lengths=[r-l-1 for l,r in zip(zeros,zeros[1:]) if r>l+1]
        print('interior positive runs',len(lengths),'odd',sum(v%2 for v in lengths),
              'edge positives',zeros[0],len(ordered)-1-zeros[-1],
              'length counts', {v:lengths.count(v) for v in sorted(set(lengths))})
