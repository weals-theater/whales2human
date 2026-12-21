"""Six timing and spectral screens, four sound checks."""
from itertools import combinations
from collections import Counter,defaultdict
from decimal import Decimal as D
from pathlib import Path
from runpy import run_path
import sys
import numpy as np
import soundfile as sf
import xlrd

helpers = run_path(str(Path(__file__).with_name('coverage.py')))
rows, intervals, times, TAGS = [helpers[k] for k in ('rows','intervals','times','TAGS')]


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
        if len(set(labels))==2:
            print(' date',date,'n, target sum, losses, coefficient',test.sum(),Y[test].sum(),losses[date].mean(0),b[-1])
    dates(key,losses)
    print('   added standardized coefficient mean, positive dates',np.mean(coefs),sum(c>0 for c in coefs))
    if binary:
        print('   positives, dates',sum(Y),len(set(labels[Y==1])))


def summarize(key,values):
    dates(key,values)
    if len(values)<=2:
        for day,v in values.items():
            print(key,day,len(v),np.mean(v,axis=0))


def swaps(n):
    indices = list(range(n))
    for i in range(0,n-1,2):
        indices[i],indices[i+1] = indices[i+1],indices[i]
    if n>1 and n%2:
        indices[-2],indices[-1] = indices[-1],indices[-2]
    return indices


def quantile(x,f):
    return f[np.searchsorted(np.cumsum(x)/sum(x),(np.arange(101)+.5)/101)]


def labels(root):
    freq,spec = spectra(root)
    low = (freq>=2000)&(freq<=16000)
    broad = (freq>=2000)&(freq<=30000)
    md = {r['codanum']:r['handv'] for r in rows(root,'S58B/codamd.csv') if r['focal']=='True'}
    by = defaultdict(lambda:defaultdict(list))
    models = defaultdict(list)
    mid = defaultdict(list)
    ripple = defaultdict(list)
    sp = {r['codanum']:r['autovpkcodastr'] for r in rows(root,'S58B/codasp.csv') if r['focal'] == 'True'}
    shape = Counter((r['codanum'], int(r['clicknum'])) for r in rows(root,'S182C/clickspec.csv'))
    def has(k, n):
        return all(shape[k, i] == 1 for i in range(1, n+1))
    groups, credits = defaultdict(list), defaultdict(list)
    for r in rows(root, 'S19A/retag.csv'):
        tag, n = r['Tag'][2:], int(r['nClicks'])
        g = intervals(r, n) if 2 <= n <= 41 else []
        if r['Focal'] == '1.0' and g:
            credits[tag[:3], n].append((tag, g))
        if tag in TAGS:
            groups[tag].append(r)
    for tag, calls in groups.items():
        calls.sort(key=lambda r:D(r['TsTo']))
        other = [(D(r['TsTo']),r) for r in calls if r['Focal']=='0.0']
        other_clicks = [v for _,q in other for v in times(q)]
        last = max(D(q['TsTo']) for q in calls)
        for r in calls:
            n, k, s = int(r['nClicks']), r['codaNUM2018'], D(r['TsTo'])

            pre = [a for u,a in other if s-10<=u<s and intervals(a,3) and times(a)[2]<s]
            if r['Focal'] != '1.0' or r['Whale'] != '1' or not (3 <= n <= 41):
                continue
            g = intervals(r, n)
            if not g or any(t != tag and max(abs(x-y) for x,y in zip(g,h)) <= D('.002')
                            for t,h in credits[tag[:3], n]):
                continue
            e = times(r)
            ipi = [D(r[f'IPI{i}'] or 0) for i in range(1,5)]
            letters = sp.get(k,'')
            if has(k,3):
                v = np.asarray([spec[k,j] for j in (1,2,3)])
                tile = v[:,low]/v[:,low].sum(1)[:,None]
                a,b,c = [quantile(x,freq[low]) for x in tile]
                qs = [(a+c)/2,quantile(tile[0]+tile[2],freq[low]),a,c]
                by['middle-bridge'][tag].append([np.mean(abs(q-b)) for q in qs])
                if md.get(k) in ('a','i') and set(letters)<=set('ai') and len(letters)==n:
                    hit = np.array([ch==md[k] for ch in letters],int)
                    def success(total,count):
                        return .5+.5*np.sign(2*total-count)
                    full = success(sum(hit),n)
                    trimmed = success(sum(hit[1:-1]),n-2)
                    random = np.mean([success(sum(hit)-u-w,n-2) for u,w in combinations(hit,2)])
                    by['trim-vote'][tag].append([trimmed,full,random,trimmed!=full])
                    if trimmed!=full:
                        by['trim-vote differs'][tag].append([trimmed,full,random])
                if all(0<x<20 for x in ipi[:3]):
                    x = v[2,broad]
                    smooth = np.convolve(np.pad(x,4,mode='edge'),np.ones(9)/9,mode='valid')
                    ripple[tag].append((unit(x-smooth),float(ipi[2]),float(ipi[0])))
            if n>=4 and len(letters)==n and set(letters)<=set('ai') and all(0<x<20 for x in ipi):
                feats = [int(q=='a') for q in letters[:3]] + [float(abs(ipi[0]-ipi[1])),
                         np.log(float(g[0])),np.log(float(g[1])),float(abs(ipi[1]-ipi[2]))]
                y = letters[2]!=letters[3]
                models['pulse-switch'].append((tag,feats,y))
                if not any(abs(v-u)<=D('.010') for v in other_clicks for u in e[:4]):
                    models['pulse-switch clean'].append((tag,feats,y))
            if pre:
                q = pre[-1]
                av = intervals(q,3)
                if n>=4:
                    mid[tag].append((float(av[0]/sum(av)),float(g[0]/sum(g[:2]))))
                if last>e[2]+8:
                    role = q['Whale']
                    prev = [(D(c['TsTo']),c['Whale']) for c in calls if e[2]-10<=D(c['TsTo'])<e[2]]
                    feats = []
                    for w in (role,'1'):
                        seq = [float(e[2]-u) for u,h in prev if h==w]
                        feats.extend([len(seq),min(seq,default=11)])
                    feats.extend([np.log(float(sum(av))),np.log(float(sum(g[:2])/sum(av)))])
                    count = sum(e[2]<u<=e[2]+8 and c['Whale']==role for u,c in other)
                    models['two-returns'].append((tag,feats,count>=2))
                    if count:
                        models['two-returns conditional'].append((tag,feats,count>=2))
    for tag,entries in mid.items():
        base = np.median([y for day,v in mid.items() if day!=tag for x,y in v])
        for (x,y),i in zip(entries,swaps(len(entries))):
            by['midpoint-voice'][tag].append([abs(y-v) for v in [.75*base+.25*x,base,.5,.75*base+.25*entries[i][0]]])
    for tag,entries in ripple.items():
        for (v,actual,first),i in zip(entries,swaps(len(entries))):
            def project(ms):
                period = 1/234.375
                tau = abs(ms/1000-round(ms/1000/period)*period)
                return v@unit(np.cos(2*np.pi*freq[broad]*tau))
            by['ripple-alias'][tag].append([project(x) for x in [actual,entries[i][1],first]])
    for k,v in by.items():
        summarize(k,v)
    for k,v in models.items():
        model(k,v)


def pcm(data,manifest):
    # Check every selected workbook, audio file and manifest before any scoring.
    helpers['audio'](data,manifest)
    selected = [name for h,name in (line.split() for line in (manifest/'may-audio.sha256').read_text().splitlines())
                if 'sw140a' in name or 'sw143a' in name]
    for name in sorted(selected):
        file = data/name
        wave,fs = sf.read(file)
        tab = xlrd.open_workbook(str(file.with_suffix('.xls'))).sheet_by_index(0)
        for i in range(1,tab.nrows):
            n,role,_,_,*alltimes = tab.row_values(i)
            t = [round(q*fs) for q in alltimes if q!='']
            if n!=len(t) or role not in (0,1) or n<3 or min(np.diff(t))<1200:
                continue
            if t[0]>=1200 and t[2]+1200<=len(wave):
                yield file.stem[2:5],np.array([wave[j:j+1200] for j in t[:3]])


def audio(root,manifest):
    models = defaultdict(list)
    stats = defaultdict(lambda:defaultdict(list))
    freq = np.fft.rfftfreq(256,1/60000)
    ix = (freq>=2000)&(freq<=16000)
    f = freq[ix]
    def band(x):
        h = abs(np.fft.rfft(x,n=256))**2
        return h[ix]/h[ix].sum()
    def measures(x):
        p = band(x)
        return np.array([f[np.searchsorted(np.cumsum(p),.5)],f[np.argmax(p)],f@p])
    for day,wave in pcm(root,manifest):
        tri = wave[:,:240]
        peak = abs(tri).max(1)
        rms = np.sqrt(np.mean(tri**2,axis=1))
        models['crest-limit'].append((day,[*peak[:2],np.log(peak[1]/rms[1])],peak[2]>=.999))
        p = band(tri[1])
        sigma = np.sqrt(((f-p@f)**2)@p)
        width = []
        for v in tri:
            y = np.cumsum(v**2)
            q = np.searchsorted(y,y[-1]*np.array([.1,.9]))
            width.append((q[1]-q[0])/60)
        row = (day,[*width[:2],*rms[:2],sigma],width[2])
        models['direct-spread'].append(row)
        if max(peak)<.999:
            models['direct-spread clean'].append(row)
        for shift in (0,720):
            a,b,c = [np.sign(x[np.argmax(abs(x))]) for x in (wave[0,:120],wave[1,shift:shift+120],wave[2,shift:shift+120])]
            stats[f'polarity-run {shift}'][day].append([b==c,a==c,c>0,c<0])
        if peak[2]<.999:
            for ratio in (.5,.75):
                z = tri[2]
                bound = ratio*peak[2]
                stats[f'flatten-cut {ratio}'][day].append(abs(measures(z)-measures(np.clip(z,-bound,bound))))
    for k,v in models.items():
        print(k)
        model(k,v,binary=k=='crest-limit')
    for k,v in stats.items():
        summarize(k,v)


if __name__=='__main__':
    labels(Path(sys.argv[1]))
    audio(Path(sys.argv[2]),Path(sys.argv[3]))
