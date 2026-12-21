"""Movement spectrum forecasts with raw-unit QR cross-check."""
from collections import Counter
from math import sin,cos,log
from pathlib import Path
import sys

import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
from windows import SEC, cases



def spectrum(steps):
    n=len(steps)
    power=(abs(np.fft.rfft(steps,axis=0)[1:])**2).sum(1)
    power[:-1]*=2
    total=power.sum()
    centered=steps-steps.mean(0)
    np.testing.assert_allclose(total,n*np.sum(centered**2),rtol=1e-10,atol=1e-12)
    return power/total if total else np.zeros_like(power)


def features(vectors):
    steps=np.diff(vectors,axis=0)
    lengths=np.linalg.norm(steps,axis=1)
    p=spectrum(steps)
    f=np.arange(1,31)/6
    left,right=spectrum(steps[:30]),spectrum(steps[30:])
    i,j=np.triu_indices(15,1)
    order=np.mean((left[i]-left[j])*(right[i]-right[j])>0)
    targets=[
        p[:3].sum(),p[18:].sum(),f@p,np.sqrt(((f-f@p)**2)@p),
        np.sqrt(p[:15]*p[1::2]).sum(),p.max(),order,
        np.minimum(left,right).sum(),(left-right)@(np.arange(1,16)/3),
        p[1::2].sum(),abs(f-1)@p,abs(np.diff(p)).sum()]
    return targets,[np.log1p(lengths.sum()),np.log1p(lengths.max())]


def design(p,a,raw,acc):
    base=[log((a.start-p.start)/SEC),log(sum(p.gaps[:3])/SEC),log(sum(a.gaps[:3])/SEC)]
    moved=raw[:,:121].copy()
    moved[1:]=np.degrees(np.unwrap(moved[1:],axis=1))
    for i,z in enumerate(moved[:,60:]):
        t=raw[i,120]
        level=[sin(t),cos(t)] if i==3 else [np.degrees(t) if i else t]
        base.extend(level+[z[-1]-z[0],abs(np.diff(z)).sum()])
    u,v,w=(log(x/SEC) for x in a.gaps[:3])
    U,V,W=(log(x/SEC) for x in p.gaps[:3])

    x,y,z=u-U,v-V,w-W
    cues=[min(x,y),min(-z,u-w),y-z,
          max(u,v,w)-min(u,v,w)-max(U,V,W)+min(U,V,W),
          -abs(2*y-x-z),min(x,y,z)-max(x,y,z),min(x,z)-y,-max(abs(y),abs(z)),
          min(y-x,z-y),abs(y)-max(abs(x),abs(z)),x-max(y,z),max(abs(y-x),abs(z-y))]
    prior,history=features(acc[60:121])
    after=features(acc[121:])[0]
    return base+history,prior,cues,after


def forecast(x,y,test):
    train=~test
    mu=x[train].mean(0)
    sd=x[train].std(0)
    sd[sd<1e-12]=1
    z=(x-mu)/sd
    m=y[train].mean()
    a=z[train]
    beta=np.linalg.solve(a.T@a+10*np.eye(a.shape[1]),a.T@(y[train]-m))
    pred=m+z[test]@beta
    # Second fit works in raw units with an explicit free intercept.
    u=np.c_[np.ones(len(x)),x]
    q,r=np.linalg.qr(np.vstack([u[train],np.diag(np.r_[0.,np.sqrt(10.)*sd])]))
    b=np.linalg.solve(r,q[:train.sum()].T@y[train])
    np.testing.assert_allclose(b[1:]*sd,beta,atol=1e-9,rtol=0)
    np.testing.assert_allclose(u[test]@b,pred,atol=1e-9,rtol=0)
    return pred,beta[-1],z[test,-1],u[test],b


def evaluate(rows,key,j):
    days=np.array([r[0] for r in rows])
    base,prior,cues,targets=map(np.array,zip(*(r[3] for r in rows)))
    x=np.c_[base,prior[:,j]]
    full=np.c_[x,cues[:,j]]
    y=targets[:,j]
    scores=[]
    misses=[]
    for d in sorted(set(days)):
        test=days==d
        b=forecast(x,y,test)[0]
        pred,slope,z,u,beta=forecast(full,y,test)
        fixed=np.median(y[~test])
        t=y[test]
        other=pred[:,None]+slope*(z[None,:]-z[:,None])
        mask=~np.eye(len(t),dtype=bool)
        loss=abs(other-t[:,None])
        donor=loss[mask].reshape(len(t),-1).mean(1)
        check=[]
        for k,v in enumerate(t):
            values=[abs(np.r_[u[k,:-1],w]@beta-v) for i,w in enumerate(u[:,-1]) if i!=k]
            check.append(np.mean(values))
        np.testing.assert_allclose(donor,check,atol=1e-9,rtol=0)
        score=[abs(b-t).mean(),abs(pred-t).mean(),abs(fixed-t).mean(),donor.mean(),slope]
        scores.append(score)
        print(key,d,len(t),*score,file=sys.stderr)
        for i,k in enumerate(np.flatnonzero(test)):
            misses.append((abs(pred[i]-t[i])-abs(b[i]-t[i]),d,*rows[k][1:3],t[i],pred[i],b[i]))
    print(key,"worst",*max(misses),file=sys.stderr)
    scores=np.asarray(scores)
    prev,added,fixed,donor,slope=scores.mean(0)
    gain=scores[:,[0,2,3]]-scores[:,[1]]
    omit=(gain.sum(0)-gain)/(len(scores)-1)
    best=min(prev,fixed,donor)
    status="открыта"
    if len(y)>=30 and len(scores)>=5:
        if added>=best or slope<=0:
            status="отклонена"
        elif added<=.99*best and omit.min()>0:
            status="кандидат"
    result=f"S06 n={len(y)}, MAE {prev:.7f} → {added:.7f}, медиана {fixed:.7f}, замены {donor:.7f}."
    note=(f"Выигрыш к истории на {sum(gain[:,0]>0)} из {len(scores)} дат, "
          f"коэффициент {slope:+.7f}, минимум против трёх контролей без одной даты {omit.min():+.7f}.")
    print(key,result,status,note,sep="\t")


if __name__=="__main__":
    rows=[(d,p.row,a.row,design(p,a,r,v)) for d,p,a,r,v in cases(*sys.argv[1:])]
    n=Counter(r[0] for r in rows)
    rows=[r for r in rows if n[r[0]]>=2]
    print("counts",len(rows),len(set(r[1] for r in rows)),sum(q*(q-1) for q in n.values()),file=sys.stderr)
    keys=[r.split("\t")[0] for r in (HERE/"ideas.tsv").read_text().splitlines()]
    assert len(keys)==12
    for j,key in enumerate(keys):
        evaluate(rows,key,j)
