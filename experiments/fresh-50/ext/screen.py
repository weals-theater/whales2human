"""Exploratory screen of the twelve frozen directions. Pass the directory containing the four pinned inputs."""
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from pathlib import Path
import sys
import numpy as np
import rdata

sys.path.insert(0,str(Path(__file__).resolve().parent))
from support import tables, paired, minutes, complete, old, new, root, gulf

class Missing(Exception):
    pass

def need(flag):
    if not flag:
        raise Missing

def num(r,key):
    need(r.get(key,'NA') not in ('NA',''))
    y=float(r[key])
    need(np.isfinite(y))
    return y

def quality(row):
    need(row['filtBool1'] in ('TRUE','FALSE'))
    return row['filtBool1']=='TRUE'

def series(bins,key='clickrate'):
    need(complete(bins,key))
    return np.asarray([num(r,key) for r in bins])

def wide(x):
    r=series(x)
    return np.mean(r>=.8*r.max())>.5

def peak(x,last=False):
    r=series(x)
    i=np.flatnonzero(r==r.max())[-1 if last else 0]
    return i>=len(r)/2,i/(len(r)-1)

def excess(x,coarse=False):
    d=series(x,'depth')
    if coarse:
        d=d[:2*(len(d)//2)].reshape(-1,2).mean(axis=1)
    path=np.abs(np.diff(d)).sum()
    need(path>0)
    return 1-abs(d[-1]-d[0])/path

def jumps(x):
    return max(abs(np.diff(series(x))))>=20

def loss_db(x):
    rate=series(x)
    p=series(x,'ppeak.max')
    change=np.diff(p)[np.diff(rate)>=4]
    need(len(change)>=2)
    return np.median(change)<-1

def fast(row):
    return num(row,'rMax')>=62

def optional(fn,*args):
    try:
        return float(fn(*args))
    except Missing:
        return np.nan

def previous_cue(fn,prior,index):
    return optional(fn,prior[index]) if prior is not None else np.nan

def pair_row(key,donor,history,target,prior,stress):
    end,_,ident,A,x=donor
    t,_,B,y=target
    _,_,P,z=history[-1]
    Q=history[-2][2]
    age=(t-end)/1000
    prev=[num(P,'depth_mean'),num(Q,'depth_mean'),num(P,'duration'),num(Q,'duration')]
    base=prev+[age,num(A,'depth_mean'),num(A,'duration')]
    stale=np.nan
    if key=='axis-mix':
        for r in [P,Q]:
            base.extend([np.sqrt(num(r,s)) for s in ['pitch_var','head_var']])
        base.append(num(A,'rMax'))
        cue=wide(x)
        truth=all(a<b for a,b in [(num(B,s),num(P,s)) for s in ['pitch_var','head_var']])
        stale=previous_cue(wide,prior,3)
    elif key=='crest-offset':
        base=prev+[peak(z,stress)[1]]
        cue=peak(x,stress)[0]
        truth=peak(y,stress)[1]
    elif key=='path-bend':
        base.extend([excess(z,stress),num(A,'rMax')])
        cue=jumps(x)
        truth=excess(y,stress)
    elif key=='swing-cost':
        if stress:
            need(quality(A))
        rates=series(x)
        level=series(x,'sel')
        before=[num(r,'odba_rms') for r in (P,Q)]
        base.extend(before+[num(P,'vspeed_mean'),np.median(rates[:3]),np.median(rates[-3:])])
        cue=np.median(level[-3:])>np.median(level[:3])
        truth=num(B,'odba_rms')>max(before)
    elif key=='flatten-db':
        base.extend([loss_db(z),quality(A),quality(P)])
        cue=loss_db(x)
        truth=loss_db(y)
        stale=previous_cue(loss_db,prior,3)
    elif key=='filter-link':
        base.extend([quality(P),quality(Q)])
        cue=not quality(A)
        truth=not quality(B)
        stale=1-previous_cue(quality,prior,2)
    elif key=='entry-reversal':
        va,vp,vq,vb=[num(r,'vspeed_mean') for r in (A,P,Q,B)]
        need(va*vp<0 and vb!=0 and vq!=0)
        base.extend([va,vp,vq,abs(va-vp)])
        cue=fast(A)
        truth=va*vb>0
        stale=previous_cue(fast,prior,2)
    else:
        raise AssertionError(key)
    return [float(truth),float(cue),stale,*base]

NAMES=['axis-mix','crest-offset','path-bend','swing-cost','flatten-db','filter-link','entry-reversal']
def score_buzz(data):
    nxt,prev,starts={},{},{}
    for series_tag in data.values():
        for t,_,r,_ in series_tag:
            assert r[''] not in starts
            starts[r['']]=t
        for u,v in zip(series_tag,series_tag[1:]):
            nxt[u[2]['']]=v
            if u[1]<=v[0]:
                prev[v[2]['']]=u
    entries=defaultdict(list)
    for group,A,h in paired(data):
        origin=h[-1][0]-starts[h[-1][2]['']]
        start,end,r,y=nxt[h[-1][2]['']]
        trial=(start+origin,end+origin,r,y)
        assert 30000<=trial[0]-A[0]<=600000
        entries[group].append((A,h,trial,prev.get(A[2])))
    print("paired onset opportunities", {k:len(v) for k,v in entries.items()})
    for key in NAMES:
        for stress in ([False,True] if key in ('crest-offset','path-bend','swing-cost') else [False]):
            matrix={}
            for k,cases in entries.items():
                rows=[]
                for case in cases:
                    try:
                        rows.append(pair_row(key,*case,stress))
                    except Missing:
                        continue
                matrix[k]=np.asarray(rows)
            train=matrix['199']
            center=train[:,3:].mean(axis=0)
            scale=train[:,3:].std(axis=0)
            scale[scale==0]=1
            z=(train[:,3:]-center)/scale
            avg=train[:,0].mean()
            beta=np.linalg.solve(z.T@z+10*np.eye(z.shape[1]),z.T@(train[:,0]-avg))
            print(key,'primary' if not stress else 'challenge','199 fit',len(train))
            for group in ['182','186']:
                test=matrix[group]
                if len(test)==0:
                    print(group,'empty')
                    continue
                truth,cue,stale=test[:,:3].T
                base=np.clip(avg+((test[:,3:]-center)/scale)@beta,0,1)
                delta=.10 if key=='swing-cost' else .05
                def loss(update):
                    err=abs(truth-np.clip(base+delta*update,0,1))
                    return err if key in ('crest-offset','path-bend') else err**2
                plain,live,constant=map(loss,[0,cue,1])
                print(group,'n cue',len(truth),int(cue.sum()),'loss base/live/all, gain',
                      *(round(float(v),7) for v in [plain.mean(),live.mean(),constant.mean(),(plain-live).mean()]))
                same=np.isfinite(stale)
                if same.any():
                    print(' old on',same.sum(),'live gain/old gain',
                          round(float((plain-live)[same].mean()),7),
                          round(float((plain-loss(stale))[same].mean()),7))

def spill(data,early,scale):
    count=Counter()
    by=defaultdict(list)
    for tag,rows in data.items():
        m=early[tag]
        t=np.rint(m[:,4]*1000).astype(int)
        assert (np.diff(t)==60000).all()
        begins=np.array([r[0] for r in rows])
        ends=np.array([r[1] for r in rows])
        for start,end,_,_ in rows:
            j=bisect_right(t,start)-1
            if not 0<=j<len(t)-1:
                count['outside']+=1
                continue
            if not t[j+1]<end<=t[j+1]+60000:
                count['not exactly two']+=1
                continue
            count['crosses']+=1
            if not np.isfinite(m[j:j+2,3:6]).all():
                count['missing']+=1
                continue
            if ((begins<t[j]+120000)&(ends>t[j])).sum()!=1:
                count['not isolated']+=1
                continue
            observed=(t[j+1]-start)/1000
            est=scale*m[j,5]
            error=abs(observed-est)
            duration=abs((end-start)/1000-scale*(m[j,5]+m[j+1,5]))
            shifted=abs(observed-scale*m[j+1,5])
            by[tag[2:4]].append([error,duration,shifted])
    print('spill-seconds','multiplier',scale,dict(count))
    by['all']=sum(by.values(),[])
    for yr,errs in sorted(by.items()):
        a=np.asarray(errs)
        print(yr,len(a),'onset/duration/late within 1s',*((a<=1+1e-9).sum(axis=0)),
              'median absolute error',np.round(np.median(a,axis=0),6))

def drift(a,b):
    lo,hi=max(a[0,0],b[0,0]),min(a[-1,0],b[-1,0])
    begins=np.arange(lo,hi-1800+1,1800)
    bins=[[] for _ in range(3)]
    skipped=Counter()
    shifts=np.arange(-20,21)
    for i,t in enumerate(begins):
        x=a[(a[:,0]>=t)&(a[:,0]<t+1800)]
        curves=np.array([np.interp(x[:,0]+s,b[:,0],b[:,1],left=np.nan,right=np.nan) for s in shifts])
        common=np.isfinite(x[:,1])&np.isfinite(curves).all(axis=0)
        if ((np.abs(np.diff(x[:,1]))>=20)&common[:-1]&common[1:]).sum()<8:
            skipped['slow']+=1
            continue
        delta=x[common,1]-curves[:,common]
        loss=np.median(abs(delta-np.median(delta,axis=1,keepdims=True)),axis=1)
        best=shifts[loss<=loss.min()+1e-10]
        if np.ptp(best)>4:
            skipped['flat']+=1
            continue
        bins[3*i//len(begins)].append(np.median(best))
    print('clock-drift thirds',[(len(z),float(np.median(z)) if z else None) for z in bins],
          'skipped',dict(skipped),'shifts',[[float(u) for u in z] for z in bins])

def errors(a,b,strict):
    rows=[]
    for i,t in enumerate(a[:,0]):
        j=bisect_right(b[:,0],t)-1
        if strict and (t>=min(a[-1,0],b[-1,0]) or j+1>=len(b)):continue
        future=bisect_left(b[:,0],t)
        if i<3 or j<3 or future>=len(b) or t-b[j,0]>=60:continue
        assert a[i-1,0]+60<=t+1e-6 and b[j-1,0]+60<=t+1e-6 and b[future,0]>=t
        u,v=a[i-3:i,1:],b[j-3:j,1:]
        if not np.isfinite([u,v]).all() or not np.isfinite([a[i,2],b[future,2]]).all():continue
        flag=np.ptp(np.r_[u[:,0],v[:,0]])>0
        diff=abs(u[:,1]-v[:,1])
        activity=u[:,1]+v[:,1]
        # Error per sqrt(total detections+1), scaled to the last observed activity.
        base=np.median(diff/np.sqrt(1+activity))*np.sqrt(1+activity[-1])
        truth=abs(a[i,2]-b[future,2])
        rows.append([flag,abs(truth-base),abs(truth-base-int(flag)),abs(truth-base-1)])
    arr=np.asarray(rows)
    print('tag-error n cue',len(rows),int(arr[:,0].sum()),'loss base/live/all gain',
          *np.round(arr[:,1:].mean(axis=0),7),round(float((arr[:,1]-arr[:,2]).mean()),7))

def devices():
    m=rdata.read_rda(new)['mtab']
    def read(tag,fields):
        return m[m.ind==tag].sort_values('datetime')[['datetime',*fields]].to_numpy(float,na_value=np.nan)
    for group in ('248','250'):
        for order in ('ab','ba'):
            print(group,order)
            labels=['sw19_'+group+v for v in order]
            drift(*(read(k,['depth_first']) for k in labels))
            for strict in (True,False):
                print('support edges' if strict else 'incl. last pair')
                errors(*(read(k,['BUZZ_pres','fluken']) for k in labels),strict)

def trio(name,tags,offset):
    shape,rank=[],[]
    for t in tags[0][:,0]:
        trajectories=[]
        marks=[]
        for tag in tags:
            i=bisect_right(tag[:,0],t)-1
            if i<5 or t-tag[i,0]>=60 or i+2>=len(tag):break
            hist=tag[i-5:i+1,:4]
            if not np.isfinite(hist[:-1]).all() or not np.isfinite(hist[-1,1]) or min(hist[:,2])!=1:break
            if not np.isfinite(tag[i+2,1]) or tag[i+2,2]!=1:break
            marks.append(any(hist[1:4,3]>0))
            trajectories.append(np.r_[hist[:,1],tag[i+2,1]])
        if len(trajectories)<3:continue
        tracks=np.asarray(trajectories)
        current=tracks[:,-2]
        u,m,d=np.argsort(current)
        if current[u]<50 or min(np.diff(current[[u,m,d]]))<20:continue
        spans=np.ptp(tracks,axis=0)
        base=spans[-2]
        truth=spans[-1]
        projection=max(0,2*base-spans[-4])
        both=marks[u] and marks[d]
        shape.append([both,abs(truth-base),abs(truth-(base-10*both)),abs(truth-(base-10)),
                      abs(truth-projection),abs(truth-max(0,projection-10*both))])
        if marks[u]==marks[d] or current[u]<=50:continue
        sep=abs(tracks-tracks[m])
        if sep[u,-2]==sep[d,-2] or sep[u,-1]==sep[d,-1]:continue
        near,far=(u,d) if sep[u,-2]<sep[d,-2] else (d,u)
        # Prior from distance history. All three latent roles are fixed at decision time.
        contrast=(sep[far,-4:-1]-sep[near,-4:-1])/(1+sep[far,-4:-1]+sep[near,-4:-1])
        p=.5+.45*np.median(contrast)
        flag=marks[near]
        truth=sep[near,-1]<sep[far,-1]
        rank.append([flag,(truth-p)**2,(truth-p-.05*flag)**2,(truth-p-.05*(1-flag))**2])
    for key,x in [('triad-shape',shape),('triad-rank',rank)]:
        a=np.asarray(x)
        print(name,offset,key,'n cue',len(a),int(a[:,0].sum()),'loss base/live/control(s) gain',
              *np.round(a[:,1:].mean(axis=0),7),round(float((a[:,1]-a[:,2]).mean()),7))

def main():
    data=tables()
    early=minutes(old)
    score_buzz(data)
    spill(data,early,60)
    spill(data,early,1)  # post hoc correction. The released column is already in seconds.
    devices()
    trio('199',[early['sw05_199'+x] for x in 'abc'],0)
    for offset in (0,-1,1):
        tags=gulf(root/'3041.pdf',offset=offset)
        swss=[np.stack((u.source*60,u.depth,np.ones(len(u.source)),u.buzz),axis=1) for u in tags]
        trio('Gulf',swss,offset)
if __name__=='__main__':
    main()
