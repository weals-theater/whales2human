"""Independent reconstruction of clipping risk and pulse-switch scores."""
from collections import defaultdict
from fractions import Fraction
from hashlib import sha256
from math import fsum,log,sqrt
from pathlib import Path
import csv
import sys

import numpy as np
import soundfile as sf
import xlrd


def brier(data):
    losses = []
    for test in sorted(data):
        training = [row for d,items in data.items() if d!=test for row in items]
        validation = np.array(data[test])
        training = np.array(training)
        scores = []
        for cut in (-2,-1):
            train = training[:,:cut]
            target = training[:,-1]
            scale = np.std(train,axis=0)
            scale[scale<1e-12] = 1
            def matrix(x):
                return np.column_stack((np.ones(len(x)), (x[:,:cut]-train.mean(0))/scale))
            design = matrix(training)
            penalty = np.diag([0]+[sqrt(10)]*(design.shape[1]-1))
            coef = np.linalg.lstsq(np.vstack([design,penalty]),np.r_[target,np.zeros(len(penalty))],rcond=None)[0]
            pred = np.clip(matrix(validation)@coef,0,1)
            scores.append(fsum((pred-validation[:,-1])**2)/len(pred))
        print(test,len(validation),sum(validation[:,-1]),'base, full, slope',*scores,coef[-1])
        losses.append(scores)
    print('day-weighted',np.mean(losses,axis=0))
    return np.mean(losses,axis=0)


def crest(root,manifest):
    pins={'inputs.sha256':'1adef0b722b52b61235717c3a09cc25107e02c18f135b1fc55a821721643c78b',
          'may-audio.sha256':'79b905ad4ea01a7eb9f2bc1d3777592b3ef12242848f2f08089458058c8f8a86'}
    paths = {}
    for name,digest in pins.items():
        text = (manifest/name).read_bytes()
        assert sha256(text).hexdigest()==digest
        for line in text.decode().splitlines():
            if any(s in line for s in ('sw140a_Coda','sw143a_Coda')):
                h,filename = line.split()
                file = root/filename
                assert sha256(file.read_bytes()).hexdigest()==h
                paths[file.name] = file
    data = defaultdict(list)
    assert len(paths)==26
    for name,xls in paths.items():
        if xls.suffix!='.xls':
            continue
        sheet = xlrd.open_workbook(str(xls)).sheet_by_index(0)
        with sf.SoundFile(paths[xls.stem+'.flac']) as wave:
            assert wave.samplerate==60000 and wave.channels==1
            for i in range(1,sheet.nrows):
                row = sheet.row_values(i)
                t = [int(round(60000*x)) for x in row[4:] if x!='']
                if row[1] not in {0,1} or len(t)!=row[0] or len(t)<3:
                    continue
                if t[0]<1200 or t[2]>len(wave)-1200 or any(y<x+1200 for x,y in zip(t,t[1:])):
                    continue
                def window(pos):
                    wave.seek(pos)
                    return [int(z)/2**31 for z in wave.read(240,dtype='int32')]
                a,b,c = map(window,t[:3])
                x,y,z = [max(map(abs,w)) for w in (a,b,c)]
                ratio = y/sqrt(fsum(v*v for v in b)/len(b))
                data[name[2:5]].append([x,y,log(ratio),int(z>=.999)])
    np.testing.assert_allclose(brier(data),[.14458479,.13563657],rtol=0,atol=1e-8)


def switch(root):
    def source(name,pin):
        blob = (root/name).read_bytes()
        if sha256(blob).hexdigest()!=pin:
            raise ValueError(name)
        return list(csv.DictReader(blob.decode('utf-8-sig').splitlines()))
    labels = {r['codanum']:r['autovpkcodastr'] for r in source('S58B/codasp.csv',
        '770af6f8057d6b88ccbf18b815015955795cbd7b20ae65733153d28cf117cb5b') if r['focal']=='True'}
    tags = '061b 078a 085a 090a 091a 097a 100a 103a 106a 114a 115b 119a'.split()
    groups,other = defaultdict(list),defaultdict(set)
    for r in source('S19A/retag.csv','17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856'):
        tag,n = r['Tag'][2:],int(r['nClicks'])
        g = tuple(Fraction(r['ICI'+str(j)] or '0') for j in range(1,min(n,41)))
        t = [Fraction(r['TsTo'])]
        for x in g:
            if x<=0:
                break
            t.append(t[-1]+x)
        if r['Focal']=='0.0':
            other[tag].update(t)
        if r['Focal']=='1.0' and 4<=n<=41 and min(g)>=Fraction(1,100):
            groups[tag[:3],n].append((tag,g,t,r))
    data = defaultdict(list)
    clean = defaultdict(list)
    for block in groups.values():
        for tag,g,t,r in block:
            if tag not in tags or r['Whale']!='1':
                continue
            if any(h!=tag and max(abs(y-x) for x,y in zip(g,q))<=Fraction(1,500) for h,q,_,_ in block):
                continue
            s = labels.get(r['codaNUM2018'],'')
            v = [Fraction(r[f'IPI{i}'] or '0') for i in [1,2,3,4]]
            if len(s)!=len(t) or any(ch not in 'ai' for ch in s) or not all(0<x<20 for x in v):
                continue
            p = [int(ch=='a') for ch in s[:3]]
            p += [float(abs(v[0]-v[1])),log(g[0]),log(g[1]),float(abs(v[1]-v[2])),int(s[2]!=s[3])]
            data[tag].append(p)
            if not any(abs(float(j)-float(k))<=.0100000001 for j in other[tag] for k in t[:4]):
                clean[tag].append(p)
    np.testing.assert_allclose(brier(data),[.08449962,.08268761],rtol=0,atol=1e-8)
    np.testing.assert_allclose(brier(clean),[.07745773,.07684612],rtol=0,atol=1e-8)


if __name__=='__main__':
    switch(Path(sys.argv[1]))
    crest(Path(sys.argv[2]),Path(sys.argv[3]))
