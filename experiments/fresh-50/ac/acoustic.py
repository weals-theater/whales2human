"""Ten exploratory tests. Run from experiments/fresh-50/ac with a private archive directory."""
from bisect import bisect_left, bisect_right
import numpy as np
from collections import defaultdict
from decimal import Decimal as D
from hashlib import sha256
from pathlib import Path
import csv
import sys
import wave

TAGS = '106a 114a 119a 061b 078a 085a 090a 091a 097a 100a 103a 115b'.split()
PINS = {
    'S19A/retag.csv': '17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856',
    'S01/DominicaCodas.csv': '53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45',
    'S58B/codasp.csv': '770af6f8057d6b88ccbf18b815015955795cbd7b20ae65733153d28cf117cb5b',
    'S182C/clickspec.csv': 'f9a0c5589022eb77c8947ed0b7db4c271ab4d8caa739cacf15fd7b6517ab1c60',
    'experiments/recipient/wham.csv': '174da5e37dd2e53d43c804602d2522ee46a1c7b1fb1aa88a8c4013bc96cdf3a0',
}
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


def spectra(root):
    valid={}
    allrows=list(rows(root,'S182C/clickspec.csv'))
    freq=np.array([float(k) for k in allrows[0] if k not in ('codanum','clicknum')])
    for r in allrows:
        k=r['codanum'],int(r['clicknum'])
        if k in valid:
            valid[k]=None
            continue
        v=np.array([float(v) for col,v in r.items() if col not in ('codanum','clicknum')])
        valid[k]=v if np.isfinite(v).all() and np.min(v)>=0 and v.sum()>0 else None
    return freq,valid


def unit(x):
    return x/np.linalg.norm(x,axis=-1,keepdims=True)


def model(key,cases,binary=True):
    labels,X,Y = zip(*cases)
    labels,X,Y = np.array(labels), np.array(X,float), np.array(Y,float)
    losses, coefs = {}, []
    for date in np.unique(labels):
        test = labels==date
        preds = []
        for features in (X[:,:-1],X):
            pred,b = ridge(features[~test], features[test], Y[~test])
            preds.append(np.clip(pred,0,1 if binary else np.inf))
        coefs.append(b[-1])
        losses[date] = np.column_stack([abs(Y[test]-p)**(2 if binary else 1) for p in preds[::-1]])
    dates(key,losses)
    print('   added standardized coefficient mean, positive dates',np.mean(coefs),sum(c>0 for c in coefs))
    if binary:
        print('   positives, dates',sum(Y),len(set(labels[Y==1])))


def original(root,fives,sixes,corrected):
    train = {5:[],6:[]}
    test_ids = {r['codaNUM2018'] for r in rows(root,'S19A/retag.csv')}
    for r in rows(root,'S01/DominicaCodas.csv'):
        if corrected:
            if not 2005<=int(r['Date'][-4:])<=2012:
                continue
            assert r['codaNUM2018'] not in test_ids
        n = int(r['nClicks'])
        if n in train and (g:=intervals(r,n)):
            train[n].append(g)
    print('S01 library five six', len(train[5]),len(train[6]))
    def log_form(g):
        return np.log(np.array([x/sum(g) for x in g],float))
    def coalesce(g,j):
        return g[:j]+[g[j]+g[j+1]]+g[j+2:]
    library = np.array([[log_form(coalesce(g,i)) for g in train[6]] for i in range(4)])
    scores = defaultdict(list)
    for tag,g in sixes:
        rowscores = []
        for i in range(4):
            obs = coalesce(g,i)
            dist = np.min(((library-log_form(obs))**2).sum(2),axis=1)
            near = dist==dist.min()
            rowscores.append([float(near[i])/sum(near), float(obs[i]==max(obs))/obs.count(max(obs)), .25])
        scores[tag].append(np.mean(rowscores,axis=0))
    dates('splice-slot',scores)
    for d,v in sorted(scores.items()):
        print('   ',d,len(v),np.mean(v,axis=0))
    history = np.stack([log_form(g) for g in train[5]])
    spans = np.array([sum(g) for g in train[5]],float)
    scale = defaultdict(list)
    for day,g in fives:
        d = ((history-log_form(g))**2).sum(1)
        center = np.median(spans[np.argsort(d,kind='stable')[:24]])
        scale[day].append([float(sum(g))/center,float(sum(g))/np.median(spans)])
    correct = []
    for tag,values in sorted(scale.items()):
        factor = np.median(values,axis=0)
        z = factor[None,:]*np.array([.95,1,1.05])[:,None]
        decision = (z>1.025).astype(int)-(z<.975).astype(int)
        print('clock date',tag,'size',len(values),'rates',factor,'decisions',decision.T.tolist())
        correct.append(decision==np.arange(-1,2)[:,None])
    print('clock-bias correct for -.05,0,+.05',np.sum(correct,axis=0),'means',np.mean(correct,axis=(0,1)))


def attribution(key,cases):
    # Exact expected accuracy under uniform within-day and length reassignment.
    groups = defaultdict(list)
    for day,n,x,y in cases:
        groups[day,n].append((x,y))
    all_cases = defaultdict(list)
    movable = defaultdict(list)
    for (day,n), a in groups.items():
        X,Y = map(np.array,zip(*a))
        avg = X.mean(0)
        for x,y in zip(X,Y):
            row = [x@y,y.mean(),avg@y]
            all_cases[day].append(row)
            if len(a)>1:
                movable[day].append(row)
    dates(key,all_cases)
    if movable:
        dates(key+' movable',movable)


def maximum(v):
    x = np.array(v)
    w = x==x.max()
    return w/w.sum()


def sound(root,controls,marks):
    digest = sha256()
    for i in range(1,1502):
        digest.update(sha256((root/'S07'/f'{i}.wav').read_bytes()).digest())
    if digest.hexdigest()!='69315b65931c9075e6c6fc0040f745825bfaf19fcbe0377202300ec74f7571ea':
        raise ValueError('S07')
    unique=set()
    onsets,phase = [],[[],[]]
    for c in sorted(rows(root,'experiments/recipient/wham.csv'), key=lambda z:int(z['clip'])):
        k=c['spectral_ids']
        if c['group'] in unique or k not in controls:
            continue
        e=controls[k]
        if D(c['start_s'])>e[0]-D('.020') or D(c['end_s'])<e[2]+D('.020'):
            continue
        if any(e[0]-D('.020')<=u<=e[2]+D('.020') for u in marks):
            continue
        unique.add(c['group'])
        if min(e[1]-e[0],e[2]-e[1]) < D('.020'):
            continue
        with wave.open(str(root/'S07'/c['file'])) as f:
            assert (f.getsampwidth(),f.getnchannels(),f.getframerate())==(2,2,120000)
            raw=np.frombuffer(f.readframes(f.getnframes()),'<i2').reshape(-1,2).astype(float)
        loc=[round((t-D(c['start_s']))*120000) for t in e[:3]]
        # Steepest increase in 12-sample trailing energy.
        t = np.array([np.argmax(raw[j-120:j+121]**2-raw[j-132:j+109]**2,axis=0)-120 for j in loc])
        power = np.mean(raw[loc[2]-1920:loc[2]-720]**2,axis=0)
        error = abs(t[2]-t[:2].mean(0))/120
        onsets.append([maximum(-power)@error,*error,maximum(-abs(t[0]-t[1]))@error])
        def corr(j,d):
            a,b = raw[j:j+480,0], raw[j+d:j+d+480,1]
            return unit(a-a.mean()) @ unit(b-b.mean())
        lag = max(range(-24,25),key=lambda d:abs(corr(loc[0],d)))
        for i,delay in enumerate([0,1440]):
            signs = [np.sign(corr(j+(delay if m else 0),lag)) for m,j in enumerate(loc)]
            a,b,c = signs
            phase[i].append([b==c,a==c,c>0,c<0])
    print('steep-onset',len(onsets),'quiet, L, R, stable, ms',np.mean(onsets,axis=0))
    for name,v in zip(['phase-channel','phase-channel late'],phase):
        print(name,len(v),'previous, first, positive, negative',np.sum(v,axis=0))


def run(root):
    freq,spec = spectra(root)
    low = (freq>=2e3)&(freq<=16e3)
    high = (freq>=18e3)&(freq<=30e3)
    def get(k,n,band):
        v = [spec.get((k,i)) for i in range(1,n+1)]
        if all(x is not None and x[band].sum()>0 for x in v):
            return unit(np.array(v)[:,band])
    sp = {r['codanum']:r['autovpkcodastr'] for r in rows(root,'S58B/codasp.csv') if r['focal'] == 'True'}
    groups,credits = defaultdict(list),defaultdict(list)
    for r in rows(root,'S19A/retag.csv'):
        tag,n = r['Tag'][2:], int(r['nClicks'])
        if r['Focal']=='1.0' and 2<=n<=41 and (g:=intervals(r,n)):
            credits[tag[:3],n].append((tag,g))
        if tag in TAGS:
            groups[tag].append(r)
    samples = defaultdict(list)
    audio,other_marks = {},[]
    fives,sixes = [],[]
    for tag,calls in sorted(groups.items()):
        calls.sort(key=lambda r:D(r['TsTo']))
        all_rows = [(D(r['TsTo']),r) for r in calls]
        other = [(u,r) for u,r in all_rows if r['Focal']=='0.0']
        marks = sorted(u for _,r in other for u in times(r))
        all_marks = sorted((u,r['codaNUM2018']) for _,r in all_rows for u in times(r))
        all_times = [v[0] for v in all_marks]
        def near(t):
            return bisect_right(marks,t+D('.010')) > bisect_left(marks,t-D('.010'))
        def clear(k,t):
            a,b = bisect_left(all_times,t-D('.010')),bisect_right(all_times,t+D('.010'))
            return all(h==k for u,h in all_marks[a:b])
        last = all_rows[-1][0]
        if tag=='061b':
            other_marks=marks
        fades = []
        for s,r in all_rows:
            n,k,w = int(r['nClicks']),r['codaNUM2018'],r['Whale']
            if not 3<=n<=41 or not (g:=intervals(r,n)):
                continue
            e = times(r)
            t = e[2]
            prior = [(u,a) for u,a in all_rows if t-10<=u<t]
            tempo = np.log(float(g[0]+g[1]))
            p = [D(r[f'IPI{i}'] or 0) for i in range(1,5)]
            if r['Focal']=='0.0' and last>t+5 and all(0<x<20 for x in p[:3]):
                history = [u for u,a in prior if a['Focal']=='0.0' and a['Whale'] not in (w,'1','')]
                feat = [len(set(a['Whale'] for u,a in prior)),len(prior),len(history),
                        float(t-max(history)) if history else 11,tempo,float(max(p[:3])-min(p[:3]))]
                y = any(t<u<=t+5 and a['Whale'] not in (w,'1','') for u,a in other)
                samples['third-arrival'].append((tag,feat,y))
                if all(clear(k,u) for u in e[:3]):
                    samples['third-arrival clean'].append((tag,feat,y))
            if r['Focal']!='1.0' or w!='1' or any(q!=tag and max(abs(x-y) for x,y in zip(g,h))<=D('.002')
                                                for q,h in credits[tag[:3],n]):
                continue
            if n==5:
                fives.append((tag,g))
            if n==6:
                sixes.append((tag,g))
            if tag=='061b':
                audio[k]=e
            eligible = [(u,a) for u,a in prior if a['Focal']=='0.0' and intervals(a,3) and times(a)[2]<t]
            if eligible and last>t+8:
                u,a = eligible[-1]
                hist = [[float(t-z) for z,q in prior if q['Whale']==role] for role in (a['Whale'],w)]
                x = [feat for v in hist for feat in (len(v),min(v))]
                ga = intervals(a,3)
                x += [len(prior),len(set(q['Whale'] for z,q in prior)),min(float(t-z) for z,q in prior),
                      np.log(float(sum(ga))),tempo]
                y = not any(t<z<=t+8 and q['Whale']==a['Whale'] for z,q in other)
                fades.append((t,x,np.log(float(ga[1]/ga[0])),np.log(float(g[1]/g[0])),y))
            L=get(k,3,low)
            if L is not None:
                base = [1-L[0]@L[1],tempo,sum(q['Focal']=='0.0' and z<t-D('.06') for z,q in prior),
                        float(t-max((z for z,q in prior if q['Focal']=='0.0' and z<t-D('.06')),default=t-11))]
                change = 1-unit(L[0]+L[1])@L[2]
                for shift in [0,-50,50]:
                    samples[f'crossing-mid {shift}'].append((tag,base+[change],near(t+D(shift)/1000)))
                if n>=4 and all(0<u<20 for u in p):
                    v = abs(np.diff(L,2,axis=1)).sum(1)/L.sum(1)
                    feat = [float(max(p[:3])-min(p[:3])),tempo,*v]
                    y = float(abs(p[3]-sorted(p[:3])[1]))
                    samples['rough-pulse'].append((tag,feat,y))
                    if not any(near(j) for j in e[:4]):
                        samples['rough-pulse clean'].append((tag,feat,y))
            seq = sp.get(k,'')
            if len(seq)==n and set(seq)=={'a','i'} and (V:=get(k,n,high)) is not None:
                x = maximum(1-(V[1:]*V[:-1]).sum(1))
                y = np.array([a!=b for a,b in zip(seq,seq[1:])],int)
                samples['high-break'].append((tag,n,x,y))
            if n>=5 and (V:=get(k,5,low)) is not None:
                x = maximum(1-(unit(V[2:]+V[:-2])*V[1:-1]).sum(1))
                y = maximum([abs(a-b)/(a+b) for a,b in zip(g[:3],g[1:4])])
                samples['tip-sharp'].append((tag,n,x,y))
                if not any(near(j) for j in e[:5]):
                    samples['tip-sharp clean'].append((tag,n,x,y))
        fades.sort(key=lambda z:z[0])
        # Adjacent swaps within a date. For odd counts, rotate the last three.
        ids = list(range(len(fades)))
        upto = len(ids) if len(ids)%2==0 else len(ids)-3
        for j in range(0,upto,2):
            ids[j],ids[j+1] = ids[j+1],ids[j]
        if len(ids)%2 and len(ids)>=3:
            ids[-3:] = ids[-2:]+ids[-3:-2]
        for (t,x,a,b,y),i in zip(fades,ids):
            samples['voice-fade'].append((tag,x+[abs(a-b)],y))
            samples['voice-fade swapped'].append((tag,x+[abs(fades[i][2]-b)],y))
    print('Original contaminated screen. Do not use for transfer.')
    original(root,fives,sixes,False)
    print('Corrected date split. 2005-2012 training only.')
    original(root,fives,sixes,True)
    for key,cases in sorted(samples.items()):
        if key.startswith(('high-break','tip-sharp')):
            attribution(key,cases)
        else:
            model(key,cases,not key.startswith('rough-pulse'))
    sound(root,audio,other_marks)


if __name__=='__main__':
    run(Path(sys.argv[1]))
