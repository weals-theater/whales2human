"""Independent recomputation of width-library and audio-index directly from sources."""
import csv
from collections import defaultdict
from functools import partial
from fractions import Fraction as F
import hashlib
from pathlib import Path
from itertools import permutations, groupby
import sys

import numpy as np
from scipy.io import wavfile
from scipy.spatial.distance import cdist

root = Path(sys.argv[1])


def read(name, pin):
    file = root/name
    if hashlib.sha256(file.read_bytes()).hexdigest() != pin:
        raise ValueError(name)
    with file.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))


def steps(r, n):
    if n > int(r['nClicks']):
        return None
    v = tuple(F(r[f'ICI{i}'] or 0) for i in range(1, n))
    if v and min(v) >= F(1, 100):
        return v


tags = '106a 114a 119a 061b 078a 085a 090a 091a 097a 100a 103a 115b'.split()
old = read('S01/DominicaCodas.csv','53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45')
new = read('S19A/retag.csv','17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856')
credits = defaultdict(list)
for row in new:
    n = int(row['nClicks'])
    if row['Focal']=='1.0' and 3<=n<=41 and (g:=steps(row,n)):
        credits[row['Tag'][:5],n].append((row,g))
valid = {}
for group in credits.values():
    for row,g in group:
        if row['Whale']!='1' or row['Tag'][2:] not in tags:
            continue
        if any(q['Tag']!=row['Tag'] and all(abs(a-b)<=F(1,500) for a,b in zip(h,g)) for q,h in group):
            continue
        valid[row['codaNUM2018']] = row,g


def width():
    train = [(r['Date'],steps(r,5)) for r in old if steps(r,5)]
    test = [(r['Tag'],g[:4]) for r,g in valid.values() if len(g)>=4]
    print('library and test',len(train),len(test))
    d0,v0 = zip(*train)
    X = np.log(np.asarray(v0,float))

    def predict(rows, old_dates):
        keys, values = zip(*rows)
        Y=np.log(np.asarray(values,float))
        neigh=[]
        ties=0
        for start in range(0,len(Y),100):
            d=cdist(Y[start:start+100,:3],X[:,:3],'sqeuclidean')
            if old_dates:
                d[np.array(keys[start:start+100])[:,None]==np.array(d0)[None,:]]=np.inf
            ix=np.argpartition(d,24,axis=1)[:,:25]
            # Explicit stable tie order for the 24th neighbor.
            for row, jj in zip(d,ix):
                if row[jj[24]]==max(row[jj[:24]]):
                    ties+=1
                    jj=row.argsort(kind='stable')[:24]
                neigh.append(X[jj[:24],3])
        ordered=np.sort(neigh,axis=1)
        middle=ordered[:,11:13].mean(1)
        lower=.7*ordered[:,2]+.3*ordered[:,3]
        upper=.7*ordered[:,21]+.3*ordered[:,20]
        print('ties at 24th neighbor',ties)
        return np.array(keys), Y[:,3]-middle, upper-lower

    _,old_errors,_=predict(train,True)
    width0=2*np.percentile(abs(old_errors),80)
    tag,errors,w=predict(test,False)
    print('global width',width0)
    def score(u,v):
        return v+10*np.maximum(0,np.maximum(-u-v/2,u-v/2))
    summaries=[]
    for day in np.unique(tag):
        i=tag==day
        v=w[i]
        e=errors[i]
        values=[score(e,v).mean(),score(e,width0).mean(),
                np.mean([score(e,np.roll(v,j)).mean() for j in range(len(v))]),
                np.mean(abs(e)<=v/2)]
        print(day,len(e),*np.round(values,8))
        summaries.append(values)
    summary=np.array(summaries)
    print('stable library local fixed shuffle coverage',summary.mean(0))
    gain=summary[:,1]-summary[:,0]
    print('gain, wins, bootstrap',gain.mean(),sum(gain>0), np.quantile(
        np.random.default_rng(336).choice(gain,(10000,len(gain))).mean(1),[.025,.975]))


def audio():
    links=read('experiments/recipient/wham.csv','174da5e37dd2e53d43c804602d2522ee46a1c7b1fb1aa88a8c4013bc96cdf3a0')
    spectra=read('S182C/clickspec.csv','f9a0c5589022eb77c8947ed0b7db4c271ab4d8caa739cacf15fd7b6517ab1c60')
    spec={(r['codanum'],int(r['clicknum'])):r for r in spectra}
    bands=[v for v in spectra[0] if v not in ('codanum','clicknum') and 2000<=float(v)<=16000]
    mat=np.exp(-2j*np.pi*np.array(bands,float)[:,None]*np.arange(480)[None,:]/120000)
    h=hashlib.sha256()
    for i in range(1,1502):
        h.update(hashlib.sha256((root/'S07'/f'{i}.wav').read_bytes()).digest())
    assert h.hexdigest()=='69315b65931c9075e6c6fc0040f745825bfaf19fcbe0377202300ec74f7571ea'
    marks=[]
    for r in new:
        if r['Tag']!='sw061b' or r['Focal']!='0.0':continue
        t=F(r['TsTo'])
        marks.append(t)
        for i in range(1,min(int(r['nClicks']),41)):
            dt=F(r[f'ICI{i}'] or 0)
            if dt<=0:break
            t+=dt
            marks.append(t)
    groups, verdicts=set(),[]
    for c in sorted(links,key=lambda a:int(a['clip'])):
        code=c['spectral_ids']
        if code not in valid or c['group'] in groups:continue
        r,g=valid[code]
        t=F(r['TsTo']); finish=t+g[0]+g[1]
        margin=F(1,50)
        if t-F(c['start_s'])<margin or F(c['end_s'])-finish<margin:continue
        if min(g[:2])<margin or any(t-margin<=m<=finish+margin for m in marks):continue
        groups.add(c['group'])
        rate, raw=wavfile.read(root/'S07'/c['file'])
        offsets=[round((a-F(c['start_s']))*rate) for a in [t,t+g[0],finish]]
        y=np.asarray([[float(spec[code,j][f]) for f in bands] for j in range(1,4)])
        x=np.array([(abs(mat@raw[u:u+480])**2).sum(1) for u in offsets])
        cost=cdist(x,y,'cosine')
        best=min(permutations(range(3)),key=lambda o:sum(cost[i,j] for i,j in enumerate(o)))
        verdicts.append((best==(0,1,2),np.array_equal(np.argsort(x.sum(1)),np.argsort(y.sum(1)))))
        if best!=(0,1,2):
            print('miss',c['clip'],best)
    print('audio-index groups recovered energy',len(verdicts),np.sum(verdicts,axis=0))


if __name__=='__main__':
    width()
    audio()
