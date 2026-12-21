"""Track comparisons from four published energy plots."""
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import argparse

import numpy as np

def require(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(path)



def extraction(pdf,script,bottom=False):
    require(script, "1ac1a5b477c97d7b55a632552b7ba6fb1fd7c7594435d05fbf26f64582d459c5")
    require(pdf, "7488d49345b84da6364e8e38933ccd4db3ac206b452c4ff6d4b494ed068e38aa")
    spec = spec_from_file_location("sparring_level", script)
    source = module_from_spec(spec)
    spec.loader.exec_module(source)
    return source.read(pdf,bottom), source.PLOTS


def score(panels,scales,offsets,jitter=None,start_delta=0):
    records = []
    for scene,g in sorted(panels.items()):
        _,_,(x0,start),(x1,end),_ = scales[scene]
        step = (end-start)/(x1-x0)
        tracks = []
        for x,level in g.values():
            diff = jitter.uniform(-.5,.5,len(x)) if jitter is not None else 0
            tracks.append((start+(x-x0+diff)*step,level))
        pair = []
        duration = end-start
        for i,(u,levels) in enumerate(tracks):
            a = tracks[1-i][0]
            a = a[(a>=start)&(a<end)]
            anchors = [j for j in range(3,len(u)-3) if u[j]>=start and u[j+3]<end and
                       np.isfinite(levels[j-3:j+4]).all()]
            j = np.array(anchors)
            past = np.median(levels[j[:,None]+np.arange(-3,0)],axis=1)
            later = np.median(levels[j[:,None]+np.arange(1,4)],axis=1)
            ref = np.median(levels[j[:,None]+[-3,-2,-1,1,2,3]],axis=1)
            diff = levels[j]-ref
            costs = abs((past-later)[:,None]+np.array([0.,1.,-1.]))
            lag = offsets[scene][:,1-i]*duration
            near,remote,warning = [],[],[]
            for z in lag:
                v = a if z==0 else np.sort(start+(a-start+z)%duration)
                delta = np.min(abs(u[j,None]-v),axis=1)
                near.append(delta<=.04)
                remote.append(delta>=.08)
                k = np.searchsorted(v,u[j]-.1,side="right")-1
                pause = u[j]-.1-v[k]
                recent = np.median(np.diff(v[k[:,None]+np.arange(-3,1)],axis=1),axis=1)
                warning.append((k>=3)&(v[k]>=u[j]-1)&(pause>1.5*recent))
            near,remote,warning = map(np.asarray,(near,remote,warning))
            def weighted(mask,y):
                denom = mask.sum(axis=1)
                return np.divide(mask@y,denom,out=np.full(len(denom),np.nan),where=denom>0)
            moved = weighted(near,diff)-weighted(remote,diff)
            base,added,reverse = [weighted(warning,y) for y in costs.T]
            pair.append(np.column_stack([moved,base,added,reverse,near.sum(axis=1),remote.sum(axis=1),
                                         warning.sum(axis=1)]))
        m = np.asarray(pair)
        with np.errstate(invalid="ignore"):
            count = np.sum(np.isfinite(m[:,:,:4]),axis=0)
            summary = np.nansum(m[:,:,:4],axis=0)/np.maximum(count,1)
            summary[count==0]=np.nan
        occupancy = []
        for idx,(x,_) in enumerate(tracks):
            x = x[(x>=start)&(x<end)]
            times = np.arange(start+start_delta,end+.001)
            table = []
            for relative in offsets[scene][:,idx]:
                u = x if relative==0 else np.sort(start+(x-start+relative*duration)%duration)
                table.append(np.diff(np.searchsorted(u,times)))
            occupancy.append(np.asarray(table))
        left,right = occupancy
        valid = (left[:,:-1]>=2)&(right[:,:-1]>=2)&(left[:,:-1]!=right[:,:-1])
        signs = np.sign(left-right)
        wins = (1-signs[:,:-1]*signs[:,1:])/2
        n = valid.sum(axis=1)
        rate = np.divide((wins*valid).sum(axis=1),n,out=np.full(len(n),np.nan),where=n>0)
        records.append(np.column_stack([summary,m[:,:,4:].sum(axis=0),rate,n]))
    return np.array(records)


def combine(records,title,detail=False):
    if detail:
        for z in records:
            print("scene",np.round(z[0],6))
    first = np.nanmean(records[:,0,:],axis=0)
    print(title,"moved, unchanged, +1, -1",first[:4],"handoff",first[7],
          "counts near remote warnings decisions",records[:,0,:][:,[4,5,6,8]].sum(axis=0))
    print("coverage panels",np.isfinite(records[:,0,:][:,[0,1,7]]).sum(axis=0))
    if detail:
        def tail(y,sgn):
            keep = np.all(np.isfinite(y),axis=0)
            actual = y[:,0].mean()
            z = y[:,1:][:,keep[1:]].mean(axis=0)
            print("observed, as good, complete shifts",actual,sum(sgn*(z-actual)>=-1e-12),len(z))
        tail(records[:,:,0],-1)
        tail(records[:,:,1]-records[:,:,2],1)
        tail(records[:,:,7],1)


def main(pdf,script):
    panels,scales = extraction(pdf,script)
    rng = np.random.default_rng(3506)
    shifts = {k:np.vstack([np.zeros(2),rng.random((999,2))]) for k in sorted(panels)}
    combine(score(panels,scales,shifts),"primary",True)
    fixed = {k:np.zeros((1,2)) for k in panels}
    bottom,_ = extraction(pdf,script,True)
    combine(score(bottom,scales,fixed),"marker base")
    combine(score(panels,scales,fixed,start_delta=.5),"offset")
    errors = [np.nanmean(score(panels,scales,fixed,jitter=rng)[:,0,0]) for _ in range(199)]
    print("moved jitter",np.quantile(errors,[.025,.5,.975]))


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("pdf","script"):
        p.add_argument(k,type=Path)
    args=p.parse_args()
    main(args.pdf,args.script)
