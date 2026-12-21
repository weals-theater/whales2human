"""Exploratory acoustic screens.
Python 3.11+ standard library. Usage in work/screen-50/ac:
python3 -IB acoustic.py ../../round31/dom/inputs
"""
from collections import Counter, defaultdict
from decimal import Decimal as D, InvalidOperation
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import csv
import sys
import wave

TAGS = '106a 114a 119a 061b 078a 085a 090a 091a 097a 100a 103a 115b'.split()
PINS = {
    'S19A/retag.csv': '17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856',
    'S01/sperm-whale-dialogues.csv': '1856c8bf915cc5ae6f928aaa2036cbbc6ad8840bb6e4f6a96aaeb96953215da2',
    'S01/DominicaCodas.csv': '53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45',
    'S58B/codamd.csv': 'e3fc6b402eeafa94a168ed215255255ed3d3acbeef2d65abe54312526b42a899',
    'S58B/codasp.csv': '770af6f8057d6b88ccbf18b815015955795cbd7b20ae65733153d28cf117cb5b',
    'S182C/clickspec.csv': 'f9a0c5589022eb77c8947ed0b7db4c271ab4d8caa739cacf15fd7b6517ab1c60',
    'experiments/recipient/wham.csv': '174da5e37dd2e53d43c804602d2522ee46a1c7b1fb1aa88a8c4013bc96cdf3a0',
    'S120/IPI_dataset.xlsx': '8e54f3e28d422e004c0f9be8ede57bc4be7744584ef63f45cf6561229749927e',
}
result = defaultdict(Counter)


def add(k, date, n=1):
    if n:
        result[k][date] += n


def check(root, name):
    path = root/name
    if sha256(path.read_bytes()).hexdigest() != PINS[name]:
        raise ValueError(name)
    return path


def rows(root, name):
    with check(root, name).open(encoding='utf-8-sig', newline='') as f:
        yield from csv.DictReader(f)


def intervals(r, n):
    if int(r['nClicks']) < n:
        return []
    g = [D(r[f'ICI{i}'] or '0') for i in range(1, n)]
    return g if min(g) >= D('.010') else []


def times(r):
    x = [D(r['TsTo'])]
    for i in range(1, min(41, int(r['nClicks']))):
        d = D(r[f'ICI{i}'] or '0')
        if d <= 0:
            break
        x.append(x[-1]+d)
    return x


import numpy as np
from scipy.spatial import cKDTree
from itertools import permutations


def dates(key, data):
    # Average equally over dates. Each row has the proposed score first.
    matrix=np.array([np.mean(v,axis=0) for v in data.values()])
    print(key, 'rows',sum(map(len,data.values())),'dates',len(data),'means',matrix.mean(0))
    if len(matrix)>1:
        delta=matrix[:,:1]-matrix[:,1:]
        omit=(delta.sum(0)-delta)/(len(delta)-1)
        print('   proposed minus rival, range omitting one score',omit.min(0),omit.max(0))
    return matrix.mean(0)


def ridge(train,test,target):
    mu,sd=train.mean(0),train.std(0)
    sd[sd<1e-12]=1
    a,b=(train-mu)/sd,(test-mu)/sd
    avg=target.mean(0)
    beta=np.linalg.solve(a.T@a+10*np.eye(a.shape[1]),a.T@(target-avg))
    return avg+b@beta,beta


def model(key, cases, binary=False, permute=False):
    if len(set(r[0] for r in cases))<2:
        print(key,'underpowered')
        return
    t,x,y,info=zip(*cases)
    t,x,y=np.array(t),np.array(x,float),np.array(y,float)
    vals,coefs=defaultdict(list),[]
    draws=[]
    rng=np.random.default_rng(334)
    for tag in np.unique(t):
        i=t==tag
        pp=[]
        for cols in (x[:,:-1],x):
            p,coef=ridge(cols[~i],cols[i],y[~i])
            pp.append(np.clip(p,0,1 if binary else np.inf))
        coefs.append(coef[-1])
        vals[tag]=np.stack([abs(pred-y[i])**(2 if binary else 1) for pred in pp[::-1]],axis=1)
        if permute:
            idays=np.where(i)[0]
            sh=x[i,-1].copy()
            lengths=np.array([info[h]['length'] for h in idays])
            pred,_=ridge(x[~i],x[i],y[~i])
            out=[]
            for j in range(999):
                for l in set(lengths):
                    sh[lengths==l]=rng.permutation(x[i,-1][lengths==l])
                p=np.clip(pred+coef[-1]*(sh-x[i,-1])/max(x[~i,-1].std(),1e-12),0,1)
                out.append(np.mean((p-y[i])**2))
            draws.append(out)
    score=dates(key,vals)
    print('   standardized cue slope',np.mean(coefs),'positive',sum(c>0 for c in coefs))
    if binary:
        print('   positives, dates, mixed exposures',int(y.sum()),len(set(t[y==1])),
              sum(len(set(x[t==u,-1]))>1 for u in set(t)))
    if permute:
        print('   shuffled loss',np.mean(draws),'tail',(1+sum(np.mean(draws,0)<=score[0]+1e-12))/1000)


def spectra(root):
    valid={}
    allrows=list(rows(root,'S182C/clickspec.csv'))
    freq=np.array([float(k) for k in allrows[0] if k not in ('codanum','clicknum')])
    for r in allrows:
        if int(r['clicknum']) > 3: continue
        k=r['codanum'],int(r['clicknum'])
        if k in valid:
            valid[k]=None
            continue
        v=np.array([float(v) for col,v in r.items() if col not in ('codanum','clicknum')])
        valid[k]=v if np.isfinite(v).all() and np.min(v)>=0 and v.sum()>0 else None
    return freq,valid


def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def bands(cases):
    arr=np.asarray([r[1] for r in cases]); y=np.asarray([r[2] for r in cases])
    xx=np.asarray([r[3] for r in cases])
    t=np.array([c[0] for c in cases])
    out=defaultdict(list)
    for tag in np.unique(t):
        alltest=t==tag
        indices=np.where(alltest)[0]
        groups=defaultdict(list)
        for i in indices:
            groups[cases[i][4]].append(i)
        scores=[]
        for cols in (arr,xx):
            p=unit(ridge(cols[~alltest],cols[alltest],y[~alltest])[0])
            mapping=dict(zip(indices,p))
            vals=[]
            for g in groups.values():
                for a,b in zip(g[::2],g[1::2]):
                    diff=(mapping[a]-mapping[b])@(y[a]-y[b])
                    vals.append(.5 if abs(diff)<1e-12 else float(diff>0))
            scores.append(vals)
        if scores[0]:
            out[tag]=np.column_stack([*scores,np.full(len(scores[0]),.5)])
            print('band-link date',tag,len(scores[0]),sum(scores[0]),sum(scores[1]))
    obs=dates('band-link',out)
    rng=np.random.default_rng(3319)
    sim=np.mean([rng.binomial(len(v),.5,19999)/len(v) for v in out.values()],axis=0)
    print('band-link paired permutation rank',(1+sum(sim>=obs[0]-1e-12))/20000)


def room(cases):
    output=defaultdict(list)
    for tag,v in cases.items():
        v.sort(key=lambda x:x[0])
        for i,(span,frac,gaps) in enumerate(v):
            if len(v)<2: continue
            j=min((a for a in (i-1,i+1) if 0<=a<len(v)),key=lambda a:abs(span-v[a][0]))
            def hit(x):
                pos=np.searchsorted(np.cumsum(gaps),x*span,side='right')
                return float(gaps[min(3,pos)]==max(gaps))/gaps.count(max(gaps))
            output[tag].append([hit(frac),max(gaps)/span,hit(v[j][1])])
    dates('entry-room',output)


def archive(dialog, selected):
    values=defaultdict(list)
    for key,events in selected.items():
        for tag,s,g in events:
            matches=[(u,h) for u,h in dialog[key] if abs(s-u)<=D('.001')]
            if len(matches)!=1:continue
            u,h=matches[0]
            if sum(abs(a-u)<=D('.001') for _,a,_ in events)!=1:continue
            errors=[(a-b)*1000 for a,b in zip(g,h)]
            rounded=[(a*1000).quantize(D('.1'))-(b*1000).quantize(D('.1')) for a,b in zip(g,h)]
            values[tag].append([float(x) for x in (abs(sum(errors)),abs(errors[0]),
                                          sum(map(abs,errors))/4,abs(sum(rounded)),abs(rounded[0]))])
    dates('archive-slip 5,2,perm2,round5,round2 ms',values)


def widths(train,test):
    x=np.array([v for _,v in train],float)
    labels=np.array([t for t,_ in train])
    def forecast(lib,points):
        idx=cKDTree(lib[:,:3]).query(points[:,:3],k=24)[1]
        d=lib[idx,3]
        q=np.quantile(d,[.1,.5,.9],axis=1)
        return abs(points[:,3]-q[1]), (q[2]-q[0])/2
    fixed=np.quantile(np.concatenate([forecast(x[labels!=t],x[labels==t])[0] for t in set(labels)]),.8)
    out=defaultdict(list)
    for t,rows_ in test.items():
        d,w=forecast(x,np.asarray(rows_))
        loss=lambda v:2*v+10*np.maximum(d-v,0)
        shuffled=(2*w[None,:]+10*np.maximum(d[:,None]-w[None,:],0)).mean(1)
        out[t]=np.column_stack([loss(w),loss(fixed),shuffled,d<=w,d<=fixed])
    dates('width-library local fixed shuffled coverage_local coverage_fixed',out)


def sound(root, controls, marks, freq, spec):
    idx=(freq>=2000)&(freq<=16000)
    unique=set()
    pred=defaultdict(list)
    for c in sorted(rows(root,'experiments/recipient/wham.csv'), key=lambda z:int(z['clip'])):
        k=c['spectral_ids']
        if c['group'] in unique or k not in controls:continue
        e=controls[k]
        if D(c['start_s'])>e[0]-D('.020') or D(c['end_s'])<e[2]+D('.020'):continue
        if any(e[0]-D('.020')<=u<=e[2]+D('.020') for u in marks):continue
        unique.add(c['group'])
        if min(e[1]-e[0],e[2]-e[1]) < D('.020'):continue
        with wave.open(str(root/'S07'/c['file'])) as f:
            assert (f.getsampwidth(),f.getnchannels(),f.getframerate())==(2,2,120000)
            raw=np.frombuffer(f.readframes(f.getnframes()),'<i2').reshape(-1,2).astype(float)
        offsets=[round((t-D(c['start_s']))*120000) for t in e[:3]]
        match=np.array([spec[k,j][idx] for j in (1,2,3)])
        for name,v in [('both',raw),('left',raw[:,:1]),('right',raw[:,1:])]:
            power=lambda a,b:np.array([(v[j+a:j+b]**2).mean() for j in offsets])
            for label,a in [('after',960),('before',-1920)]:
                r=10*np.log10(power(a,a+480)/power(0,240))
                pred['tail-memory '+label+' '+name].append(abs(r[2]-np.array([r[1],r[0],r[:2].mean()])))
            for shift in (0,1440):
                windows=np.array([v[j+shift:j+shift+480] for j in offsets])
                psd=(abs(np.fft.rfft(windows,n=512,axis=1))**2).sum(2)[:,idx]
                cost=unit(psd)@unit(match).T
                sims=[sum(cost[i,j] for i,j in enumerate(order)) for order in permutations(range(3))]
                win=float(sims[0]==max(sims))/sims.count(max(sims))
                energy=np.array_equal(np.argsort(psd.sum(1)),np.argsort(match.sum(1)))
                pred[f'audio-index {shift} {name}'].append([win,int(energy)])
    for k,v in pred.items():
        print(k,len(v),'means',np.mean(v,0))


def run(root):
    digest=sha256()
    for n in range(1,1502):
        digest.update(sha256((root/'S07'/f'{n}.wav').read_bytes()).digest())
    if digest.hexdigest()!='69315b65931c9075e6c6fc0040f745825bfaf19fcbe0377202300ec74f7571ea':
        raise ValueError('S07')
    train=[(r['Date'],np.log(np.asarray(intervals(r,5),float))) for r in rows(root,'S01/DominicaCodas.csv')
           if intervals(r,5)]
    dialog,paired,library,inside=[defaultdict(list) for _ in range(4)]
    for r in rows(root,'S01/sperm-whale-dialogues.csv'):
        if intervals(r,5):
            dialog[r['REC'],r['Whale'],int(r['nClicks'])].append((D(r['TsTo']),intervals(r,5)))
    md = {r['codanum']:r for r in rows(root,'S58B/codamd.csv') if r['focal'] == 'True'}
    sp = {r['codanum']:r['autovpkcodastr'] for r in rows(root,'S58B/codasp.csv') if r['focal'] == 'True'}
    freq,spec=spectra(root)
    mask=(freq>=2000)&(freq<=16000)
    groups,credits=defaultdict(list),defaultdict(list)
    for r in rows(root, 'S19A/retag.csv'):
        tag,n=r['Tag'][2:],int(r['nClicks'])
        g=intervals(r,n) if 2<=n<=41 else []
        if r['Focal']=='1.0' and g:
            credits[tag[:3],n].append((tag,g))
        if tag in TAGS:
            groups[tag].append(r)
    controls,amarks={},[]
    broad,pulse,mixed,manual,halves=[],[],[],[],[]
    for tag,calls in groups.items():
        calls.sort(key=lambda r:D(r['TsTo']))
        other=[(D(r['TsTo']),r) for r in calls if r['Focal']=='0.0']
        marks=[t for _,r in other for t in times(r)]
        if tag=='061b':amarks=marks
        for r in calls:
            n,k,s=int(r['nClicks']),r['codaNUM2018'],D(r['TsTo'])
            if intervals(r,5):
                paired[r['REC'],r['Whale'],n].append((tag,s,intervals(r,5)))
            if r['Focal']!='1.0' or r['Whale']!='1' or not (3<=n<=41):continue
            g=intervals(r,n)
            if not g or any(t!=tag and max(abs(x-y) for x,y in zip(g,h))<=D('.002')
                            for t,h in credits[tag[:3],n]):continue
            e=times(r)
            if tag=='061b':controls[k]=e
            if n>=5:
                library[tag].append(np.log(np.array(g[:4],float)))
                first=next((u for u,_ in other if s<u<e[4]),None)
                if first is not None:
                    inside[tag].append((float(e[4]-s),float((first-s)/(e[4]-s)),list(map(float,g[:4]))))
            logg=np.log(np.array(g[:2],float)).tolist()
            activity=[sum(e[2]-10<=u<=e[2] for u,_ in other),
                      sum(e[2]-10<=D(z['TsTo'])<=e[2] and z['Focal']=='1.0' for z in calls)]
            ipi=[float(r[f'IPI{i}'] or 0) for i in range(1,5)]
            if n>=4 and min(ipi)>0:
                m=np.mean(ipi[:2])
                x=[abs(ipi[2]-m),m,*logg,*activity,int(any(s<u<=e[2] for u,_ in other))]
                near=any(abs(v-u)<=D('.01') for v in e[:4] for u in marks)
                early=int(any(s-2<u<=e[2]-2 for u,_ in other))
                pulse.append((tag,x,abs(ipi[3]-m),dict(near=near,early=early,valid=max(ipi)<65535)))
            if all(spec.get((k,j)) is not None for j in (1,2,3)):
                raw=np.array([spec[k,j] for j in (1,2,3)])
                x=raw[:,mask]
                if np.min(x.sum(1))<=0:raise ValueError(k)
                norm=x/x.sum(1,keepdims=True)
                h=-(norm*np.log(np.maximum(norm,1e-50))).sum(1)
                nxt=next(((u,a) for u,a in other if u>e[2]),None)
                if nxt and D('.25')<=nxt[0]-e[2]<=6 and intervals(nxt[1],3):
                    old=[a for u,a in other if e[2]-10<=u<e[2]]
                    if old and old[-1]['Whale']==nxt[1]['Whale'] and intervals(old[-1],3) and times(old[-1])[2]<e[2]:
                        close=any(abs(u-e[2])<=D('.01') for u in marks)
                        xx=[*np.log(np.array(intervals(old[-1],3),float)),*logg,*activity,*h]
                        a,b=intervals(nxt[1],3)
                        broad.append((tag,xx,abs(np.log(float(a/b))),dict(near=close)))
                if k in md:
                    adj=x+1e-9*x.mean(1,keepdims=True)
                    flat=np.mean(np.exp(np.log(adj).mean(1))/adj.mean(1))
                    yy=int(not md[k]['handv'].strip())
                    zz=[*logg,*np.log(x.max(1)),*np.log(x.sum(1)),flat]
                    manual.append((tag,zz,yy,dict(length=n)))
                    if md[k]['handv'] in ('a','i'):
                        halves.append((tag,unit(raw[1,(freq>=2000)&(freq<=7000)]),
                                       unit(raw[1,(freq>=9000)&(freq<=16000)]),
                                       [np.log(raw[1].sum()),logg[0]],(n,md[k]['handv'])))
            seq=sp.get(k,'')
            if k in md and md[k]['handv'] in ('a','i') and len(seq)==n and set(seq)==set('ai'):
                if min(seq.count('a'),seq.count('i'))==1:
                    c=min('ai',key=seq.count)
                    x=[n,int(c=='i'),int(seq[0]==c)]
                    mixed.append((tag,x,int(md[k]['handv']==c),dict(length=n,last=seq[-1]==c)))
    model('broad-reply',broad)
    model('broad-reply clean',[r for r in broad if not r[3]['near']])
    model('pulse-relax',pulse)
    model('pulse-relax clean',[r for r in pulse if not r[3]['near']])
    model('pulse-relax early',[(t,x[:-1]+[d['early']],y,d) for t,x,y,d in pulse])
    good=[r for r in pulse if r[3]['valid']]
    model('pulse-relax no65535',good)
    model('pulse-relax no65535 clean',[r for r in good if not r[3]['near']])
    model('pulse-relax no65535 early',[(t,x[:-1]+[d['early']],y,d) for t,x,y,d in good])
    model('minority-edge',mixed,True,True)
    print('minority counts by first,last,outcome',Counter((x[-1],d['last'],y) for t,x,y,d in mixed))
    model('manual-flat',manual,True)
    control=defaultdict(list)
    for t,x,y,_ in manual:
        prevalence=np.mean([v for u,xx,v,d in manual if u!=t])
        control[t].append([(y-prevalence)**2, y**2])
    dates('manual-flat sensitivity prior prevalence vs zero',control)
    lens=sorted(set(r[3]['length'] for r in manual))
    model('manual-flat length',[(t,[int(d['length']==n) for n in lens]+x,y,d) for t,x,y,d in manual],True)
    bands(halves)
    room(inside)
    archive(dialog,paired)
    widths(train,library)
    sound(root,controls,amarks,freq,spec)


if __name__=='__main__':
    run(Path(sys.argv[1]))
