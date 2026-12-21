"""Exploratory paired and three-tag screens. Inputs via data33 and support.py."""
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from itertools import product
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.distance import cdist

sys.path.insert(0,str(Path(__file__).resolve().parent))
from data33 import old, nw, groups, pairs19, swss


@dataclass
class Row:
    group: str
    tag: str
    t: int
    features: list
    cue: float
    control: float
    target: object
    opposed: bool = False


def predict(train,test):
    X = np.asarray([r.features for r in train],float)
    Y = np.asarray([r.target for r in train],float)
    s = X.std(axis=0)
    s[s<1e-9]=1
    D = cdist(np.array([r.features for r in test])/s,X/s,'cityblock')
    keys=[(r.tag,r.t) for r in train]
    result=[]
    for d in D:
        chosen={}
        for j in np.argsort(d,kind='stable'):
            chosen.setdefault(keys[j],j)
            if len(chosen)==25:
                break
        if len(chosen)<25:
            raise ValueError("short training set")
        result.append(Y[list(chosen.values())].mean(axis=0))
    return np.array(result)


def history(table, group):
    for b in group.split():
        B=table[b]
        for a in group.split():
            if b==a:
                continue
            A=table[a]
            for i in range(5,len(B)):
                t = B[i,0]
                j = bisect_right(A[:,0],t)-1
                if j<5 or t-A[j,0]>=600:
                    continue
                H,K=A[j-5:j+1], B[i-5:i+1]
                if not np.all(H[:,2]==1) or not np.all(K[:,2]==1):
                    continue
                if (not np.isfinite([H[-1,1],K[-1,1]]).all() or min(H[-1,1], K[-1,1])<100
                        or not np.isfinite(H[:-1]).all() or not np.isfinite(K[:-1]).all()):
                    continue
                yield b,i,H,K,B[i:i+5]


def complete(f,n,cols):
    return len(f)>=n and (f[:n,2]==1).all() and np.isfinite(f[:n,cols]).all()


def move(x):
    return [x[-1,1], *np.diff(x[:,1])]


def layers(x,pos,offset):
    seen=set(np.floor((x[:-1,1]-offset)/25))-{np.floor((pos-offset)/25)}
    spans=[abs(25*v+offset+12.5-pos) for v in seen]
    return seen,[len(seen), min(spans,default=0),np.mean(spans) if spans else 0]


def pairs():
    tasks=defaultdict(list)
    for group in groups+pairs19:
        table=old if group in groups else nw
        for b,i,h,k,f in history(table,group):
            U,V=h[:-1],k[:-1]
            own=move(k)+list(V[:,3:].ravel())
            both=own+move(h)
            mark=int(U[-2,3]>0)
            stale=int(U[-4,3]>0)
            def add(key,features,cue,control,target,opposed=False):
                tasks[key].append(Row(group,b,i,features,cue,control,target,opposed))
            if table is old:
                starts=sum(U[-3:-1,3])
                if starts>=1 and complete(f,1,[3]):
                    add("buzz-surplus",both+[sum(U[-3:-1,6])],int(starts>=2),
                        int(sum(U[:2,3])>=2),max(0,f[0,3]-1))
                active=U[-2,5:7].sum()
                if active>0 and complete(f,1,[5,6]):
                    values=np.vstack([U[:,5:7],V[:,5:7],f[:1,5:7]])
                    if values.min()>=0 and max(values.sum(axis=1))<=60+1e-6:
                        rc,buzz=f[0,5:7]
                        y=np.array([rc,buzz,max(0,60-rc-buzz)])
                        add("minute-budget",both+[active],int(U[-2,6]>=.2*active),0,y/y.sum())
                if abs(V[-1,7])>abs(V[-2,7]) and complete(f,2,[7]):
                    add("pitch-curl",own,mark,stale,int(max(abs(f[:2,7]))<=abs(V[-1,7])))
                continue

            if sum(U[:4,3])==2 and complete(f,4,[3]) and sum(f[:4,3])==2:
                def adjacent(z):
                    return int(abs(np.diff(np.flatnonzero(z))[0])==1)
                add("cluster-bins",own,adjacent(U[:4,3]),0,adjacent(f[:4,3]))
            pos=k[-1,1]
            if abs(pos-V[-1,1])>=10 and complete(f,4,[1]):
                side=int(np.sign(h[-1,1]-pos))
                observed=0
                for z in f[1:4,1]:
                    if z<=min(k[:,1])-10 or z>=max(k[:,1])+10:
                        observed=int(np.sign(z-pos))
                        break
                momentum=int(np.sign(pos-V[-1,1]))
                add("excursion-side",both,mark*side,mark*momentum,np.eye(3)[observed],
                    bool(mark and side*momentum<0))
            if complete(f,5,[1]):
                for offset,key in [(0,"return-band"),(12.5,"return-shift")]:
                    if len(set(np.floor((V[:,1]-offset)/25)))<2:
                        continue
                    seen,extra=layers(k,pos,offset)
                    y=np.mean([v in seen for v in np.floor((f[1:5,1]-offset)/25)])
                    add(key,both+extra,mark,0,y)
                    if not offset:
                        add("return-donor",both+layers(h,pos,offset)[1],mark,0,y)
            if ((pos-V[-1,1])*(V[-1,1]-V[-2,1])>0 and complete(f,4,[1])
                    and complete(f,3,[3]) and sum(f[:3,3])==1):
                speed=abs(np.diff(f[:4,1]))
                if sum(speed==speed.min())==1:
                    add("buzz-minimum",both,mark,stale,int(f[speed.argmin(),3]))
    return tasks


def trio(series,name):
    output=[]
    for t in series[0][:,0]:
        idx=[bisect_right(d[:,0],t)-1 for d in series]
        if any(j<5 or t-d[j,0]>=600 for d,j in zip(series,idx)):
            continue
        H=[d[j-5:j+1] for d,j in zip(series,idx)]
        if not all(np.all(x[:,2]==1) and np.isfinite(x[:,1]).all()
                   and np.isfinite(x[:-1,3]).all() for x in H):
            continue
        now=np.array([x[-1,1] for x in H])
        l,m,r=np.argsort(now)
        if now[l]<50 or min(now[m]-now[l],now[r]-now[m])<20:
            continue
        if any(not complete(series[h][idx[h]:],3,[1]) for h in [l,r]):
            continue
        changes=[series[h][idx[h]+2,1]-now[h] for h in [l,r]]
        hit=int(min(changes)>=10 or max(changes)<=-10)
        features=[]
        for h in (l,r):
            features+=move(H[h])+list((H[h][:-1,3]>0).astype(int))
        flags=[int(any(H[m][j:j+3,3]>0)) for j in (1,2,0)]
        output.append(Row(name,'trio',t,features,flags[0],flags[1:],hit))
    return output


def plot():
    # One zero offset per whole panel, measured in vertical pixels.
    start=max(q[0,0] for q in swss)
    stop=min(q[-1,0] for q in swss)
    replay={}
    for delta in product([0,-1,1],repeat=3):
        use=set()
        switches=set()
        for t in np.arange(start+3000,stop-1800+1,600):
            i=[int((t-x[0,0])/600) for x in swss]
            if any(not np.isfinite(q[j-5:j+1,1]).all() for q,j in zip(swss,i)):
                continue
            z=np.array([q[j,1] for q,j in zip(swss,i)])+4*np.array(delta)
            prev=np.array([q[j-2,1] for q,j in zip(swss,i)])+4*np.array(delta)
            marks=[any(q[j-4:j-1,3]) for q,j in zip(swss,i)]
            l,m,r=np.argsort(z)
            if z[l]<50 or min(z[m]-z[l],z[r]-z[m])<20 or marks[l]==marks[r]:
                continue
            use.add((t,m))
            project=z+1.5*(z-prev)
            def rank(b):
                return int(b>max(project[l],project[r]))-int(b<min(project[l],project[r]))
            if rank(project[m])!=rank(project[m]+(10 if marks[r] else -10)):
                switches.add((t,m))
        replay[delta]=use,switches
    core=replay[(0,0,0)][0]
    common=set.intersection(*(v[0] for v in replay.values()))
    print("plot-prefix original",len(core),"common",len(common),"range",
          min(len(v[0]) for v in replay.values()), max(len(v[0]) for v in replay.values()))
    for d,(u,sw) in replay.items():
        print("calibration",d,len(u),len(sw),len(sw&core),len(sw&common),
              sorted(int(t//600) for t,m in sw&core))
    print("calibrations changing original retained cases",sum(bool(sw&core) for _,sw in replay.values()))


def score(key,rows):
    early=key in ("buzz-surplus","minute-budget","pitch-curl")
    values=[]
    for group in sorted(set(r.group for r in rows)):
        if early and group==groups[0]:
            continue
        train=[r for r in rows if (r.group==groups[0] if early else r.group!=group)]
        test=[r for r in rows if r.group==group]
        base=predict(train,test)
        cue=np.array([r.cue for r in test])
        older=np.array([r.control for r in test])
        y=np.array([r.target for r in test])
        control={}
        if key=="minute-budget":
            def change(mask,to):
                z=base.copy()
                amount=np.minimum(base[:,0],.05)*mask
                z[:,0]-=amount
                z[:,to]+=amount
                return z
            control["always"]=change(1,1)
            control["residual"]=change(cue,2)
            pred=change(cue,1)
        elif key=="excursion-side":
            def moveprob(signal):
                z=base.copy()
                for n,side in enumerate(signal):
                    if side:
                        amount=min(z[n,0],.08)
                        z[n,0]-=amount
                        z[n,side]+=amount
                return z
            control["momentum"]=moveprob(older)
            control["reverse"]=moveprob(-cue)
            pred=moveprob(cue)
        else:
            offset=.10 if key in ("buzz-surplus","joint-drift","cluster-bins") else .08
            def raiseby(sign):
                return np.minimum(base+offset*sign,np.inf if key=="buzz-surplus" else 1)
            pred=raiseby(cue)
            if key in ("buzz-surplus","pitch-curl","cluster-bins"):
                control["always"]=raiseby(1)
            if key in ("buzz-surplus","pitch-curl","buzz-minimum"):
                control["older"]=raiseby(older)
            if key=="joint-drift" and group=="Gulf":
                control["shift earlier"]=raiseby(older[:,0])
                control["shift later"]=raiseby(older[:,1])
        def loss(p):
            if key.startswith('return-') or key=="buzz-surplus":
                return abs(y-p)
            z=(y-p)**2
            return z if z.ndim==1 else z.sum(axis=1)
        e,v=loss(base),loss(pred)
        checks={k:float(loss(p).mean()) for k,p in control.items()}
        if key in ('buzz-minimum','joint-drift'):
            null=e.copy()
            for tag in set(r.tag for r in test):
                ix=np.array([r.tag==tag for r in test])
                if ix.sum()>1:
                    # Each cue visits all positions except itself once.
                    p=(cue[ix].sum()-cue[ix])/(ix.sum()-1)
                    null[ix]=p*loss(raiseby(1))[ix]+(1-p)*e[ix]
            checks["rotation"]=float(null.mean())
        if key=="cluster-bins":
            checks["permuted"]=float(.5*(loss(raiseby(1))+e).mean())
        gain=e-v
        print(key,group,len(test),"cued",np.count_nonzero(cue),"ntrain",len(train),
              "base,rule,gain", np.round([e.mean(),v.mean(),gain.mean()],8),
              "wins/losses",int((gain>1e-10).sum()),int((gain< -1e-10).sum()),checks)
        if key=="excursion-side":
            op=[r.opposed for r in test]
            print("opposed",sum(op),gain[op].mean())
        values.append([e.mean(),v.mean(),gain.mean()])
    print("average",key,np.round(np.mean(values,axis=0),8))


if __name__=="__main__":
    cases=pairs()
    cases["joint-drift"]=trio([old[z] for z in groups[0].split()],"199")+trio(swss,"Gulf")
    for key in sorted(cases):
        score(key,cases[key])
    plot()
