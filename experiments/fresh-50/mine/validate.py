"""Post hoc independent audit of longest-run. Input is a private data directory."""
from collections import defaultdict
import csv
from hashlib import sha256
from itertools import pairwise, groupby
from math import fsum, log, isfinite
from pathlib import Path
from statistics import fmean, median
import sys

import numpy as np
from scipy.io import loadmat


def checked(root, name, digest):
    path = root/name
    if sha256(path.read_bytes()).hexdigest()!=digest:
        raise ValueError(name)
    return path


def training(root):
    clicks = checked(root, "data/dswp/buzz_clicks.csv",
                     "1b5244e499b29724b8c09d80d9061bd679816ea4fe9249227715401bb5c26b75")
    events = checked(root, "data/dswp/buzz_events.csv",
                     "69c6d1d6d615d947f16f199446d461ea818a8e12ec5cb0d04243f8f450e9bf2a")
    stamps = defaultdict(dict)
    with clicks.open(encoding="utf-8-sig") as f:
        rows = csv.reader(f)
        next(rows)
        for event, number, stamp in rows:
            if int(number) in stamps[event]:
                raise ValueError("duplicate mark")
            stamps[event][int(number)] = float(stamp)
    with events.open(encoding="utf-8-sig") as f:
        rows = csv.reader(f)
        next(rows)
        for r in rows:
            entries = stamps.pop(r[0])
            times = [entries[k] for k in range(1,len(entries)+1)]
            if len(times)!=int(r[14]):
                raise ValueError("DSWP count")
            yield (r[1],r[3]),int(r[5]),times,float(r[13])
    if stamps:
        raise ValueError("unused DSWP marks")


def external(root):
    mat = checked(root,"sw17_196a_data.mat",
                  "8cd541c121e667bb77ff988c332929bd520c47cedf5d3e270acf3921d006e004")
    dives = loadmat(mat, struct_as_record=False, squeeze_me=True, variable_names=["whale"])["whale"]
    for dive in dives:
        if not isfinite(dive.buzz_no):
            continue
        samples = [dive.CLbuzz] if dive.buzz_no==1 else list(dive.CLbuzz)
        if len(samples)!=int(dive.buzz_no):
            raise ValueError("event count")
        nums = np.atleast_1d(dive.buzz_no_cl)
        lengths = np.atleast_1d(dive.buzz_dur_sec)
        for j,(t,n,s) in enumerate(zip(samples,nums,lengths,strict=True),1):
            times = list(map(float,np.ravel(t)))
            if len(times)!=int(n):
                raise ValueError("Azores count")
            yield int(dive.dive_no),j,times,float(s)


def rebuild(label, stream, products=False):
    grouped = defaultdict(dict)
    audit = []
    events = flips = changes = 0
    for dive,j,t,seconds in stream:
        events += 1
        if len(t)<10 or not all(map(isfinite,t)) or not all(a<b for a,b in pairwise(t)):
            continue
        gaps = [b-a for a,b in pairwise(t)]
        duration = t[-1]-t[0]
        m = median(gaps)
        # The screen tests a relative deviation in floating-point arithmetic.
        # Multiplication by ten is equivalent in exact arithmetic, but moves
        # observations on the inclusive 10% boundary in one training train.
        relative = [abs(g/m-1)<=.10 for g in gaps]
        scaled = [9*m <= 10*g <= 11*m for g in gaps]

        def longest(flags):
            lengths = [sum(1 for _ in block) for good,block in groupby(flags) if good]
            return max(lengths,default=0)
        run = longest(relative)
        if scaled != relative:
            flips += sum(x!=y for x,y in zip(scaled,relative))
            changes += int(run!=longest(scaled))
            if run!=longest(scaled):
                print(label,"training run boundary case N, relative, scaled", len(t),run,longest(scaled))
        if products:
            run = longest(scaled)
        fraction = run/(len(t)-1)
        # With one-based labels, click 10 ends exactly nine completed intervals.
        elapsed = fsum(gaps[:9])
        if abs(elapsed-(t[9]-t[0]))>1e-9:
            raise ValueError("tenth mark mismatch")
        timing = [fsum(gaps[:k])/duration if len(gaps)>=k else np.nan for k in (8,9,10)]
        if j in grouped[dive]:
            raise ValueError("duplicate event")
        grouped[dive][j] = (j,log(duration),log(m),log(len(t)),fraction,*timing)
        audit.append((len(t),abs(duration-seconds),elapsed,elapsed/duration,run,fraction))
    cases = []
    for key,d in sorted(grouped.items()):
        for j,k in pairwise(sorted(d)):
            if k==j+1:
                cases.append((key,d[j],d[k][4]))
    print(label,"boundary disagreements gaps events",flips,changes)
    print(label,"events eligible pairs groups",events,len(audit),len(cases),len({v[0] for v in cases}))
    print("first eligible n span_discrepancy t10_s t10_fraction longest_gaps longest_fraction",
          *[round(x,9) for x in audit[0]])
    print("largest span discrepancy",round(max(v[1] for v in audit),9),
          "mean current t10_fraction, next longest_fraction",
          round(fmean(v[1][6] for v in cases),9),round(fmean(v[2] for v in cases),9))
    return cases


def disjoint(rows, reverse):
    # Earliest and latest maximal sets are both maximum size on chains.
    taken, result = set(),[]
    for d,v,y in (reversed(rows) if reverse else rows):
        keys = {(d,v[0]),(d,v[0]+1)}
        if keys.isdisjoint(taken):
            result.append((d,v,y))
            taken.update(keys)
    if len(taken)!=2*len(result):
        raise ValueError("pair overlap")
    return result[::-1] if reverse else result


def fit(x,y):
    # SVD of the standardized design gives ridge with slope penalty 1.
    mu = np.array(list(map(fmean,x.T)))
    sd = np.sqrt(np.mean((x-mu)**2,axis=0))
    u,s,vt = np.linalg.svd((x-mu)/sd,full_matrices=False)
    beta = vt.T @ ((s/(s*s+1))*(u.T@(y-fmean(y))))
    return lambda z: (z-mu)/sd @ beta + fmean(y), beta[-1]


def evaluate(name, train, test, click=10, details=False):
    cols = [0,1,2,3,4,click-4]
    train = [(d,x,y) for d,x,y in train if isfinite(x[cols[-1]])]
    x = np.array([r[1] for r in train])[:,cols]
    y = np.array([r[2] for r in train])
    control,_ = fit(x[:,:-1],y)
    forecast,beta = fit(x,y)
    matrix = []
    groups = defaultdict(list)
    for d,v,response in test:
        groups[d].append((v,response))
    for dive,rows in groups.items():
        v = np.array([r[0] for r in rows])[:,cols]
        target = np.array([r[1] for r in rows])
        z = v.copy()
        h = len(rows)//2
        z[:,-1] = np.concatenate((v[h:,-1],v[:h,-1]))
        predictions = np.column_stack((control(v[:,:-1]),forecast(v),forecast(z)))
        errors = abs(predictions-target[:,None]).mean(axis=0)
        matrix.append(errors)
        if details:
            print("dive",dive,len(rows),*np.round(errors,9))
            if len(matrix)==1:
                print("first external pair t10_fraction, target, forecasts",
                      *np.round([v[0,-1],target[0],*predictions[0]],9))
    loss = np.array(matrix)
    delta = loss[:,0]-loss[:,1]
    print(name,"click",click,"fit test dives",len(train),len(test),len(groups),
          "slope",round(float(beta),9),"history cue rotated",*np.round(loss.mean(axis=0),9))
    print("gain",round(float(delta.mean()),9),"wins",sum(delta>0),
          "minimum omission",round(float((delta.sum()-delta.max())/(len(delta)-1)),9))


root = Path(sys.argv[1])
train = rebuild("DSWP",training(root))
test = rebuild("Azores",external(root))
evaluate("full",train,test,details=True)
alternate = rebuild("DSWP scaled",training(root),products=True)
evaluate("equivalent boundary sensitivity",alternate,test)
for mark in (9,11):
    evaluate("adjacent-mark sensitivity",train,test,mark)
for reverse in (False,True):
    key = "latest" if reverse else "earliest"
    held = disjoint(test,reverse)
    evaluate("thin test "+key,train,held)
    evaluate("thin both "+key,disjoint(train,reverse),held)
