"""Rebuild all five screen candidates from raw rows and compare each day's scores."""
import csv
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from math import fsum, log, sqrt
from pathlib import Path
from statistics import mean, median
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import numpy as np

DATES = '106a 114a 119a 061b 078a 085a 090a 091a 097a 100a 103a 115b'.split()


def table(path, digest):
    assert sha256(path.read_bytes()).hexdigest()==digest
    with path.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))


def trials(tagdir, archive):
    spectra = defaultdict(list)
    rows = table(archive/'S182C/clickspec.csv',
                 'f9a0c5589022eb77c8947ed0b7db4c271ab4d8caa739cacf15fd7b6517ab1c60')
    cols = sorted((float(k), k) for k in rows[0] if k not in ('codanum','clicknum') and 2e3<=float(k)<=16e3)
    for r in rows:
        spectra[r['codanum'], int(r['clicknum'])].append([float(r[k]) for _, k in cols])
    valid = {k:v[0] for k,v in spectra.items() if len(v)==1 and min(v[0])>=0 and fsum(v[0])>0}
    rows = table(tagdir/'S19A/retag.csv',
                 '17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856')
    views = defaultdict(list)
    for r in rows:
        n = int(r['nClicks'])
        if 3<=n<=41 and r['Focal']=='1.0':
            g = tuple(Fraction(r['ICI'+str(i)] or '0') for i in range(1,n))
            if min(g)>=Fraction(1,100):
                views[r['Tag'][2:5],n].append((r,g))
    items = []
    for group in views.values():
        for r,g in group:
            d,k = r['Tag'][2:],r['codaNUM2018']
            if d not in DATES or r['Whale']!='1':
                continue
            if any(t['Tag']!=r['Tag'] and max(map(abs,(u-v for u,v in zip(g,h))))<=Fraction(1,500)
                   for t,h in group):
                continue
            if all((k,i) in valid for i in (1,2,3)):
                m = 4 if len(g)>=3 and (k,4) in valid else 3
                items.append((d,Decimal(r['TsTo']),k,g,[valid[k,i] for i in range(1,m+1)]))
    return [v for v,_ in cols], sorted(items)


def regress(records, out):
    for key, rows in records.items():
        for day in set(x[0] for x in rows):
            train, test = [[z[1] for z in rows if (z[0]==day)==want] for want in (False,True)]
            x, y = [np.array(v,float) for v in (train,test)]
            def evaluate(k, shift):
                u,v = x[:,:k],y[:,:k].copy()
                if shift:
                    v[:, -1] = v[(np.arange(len(v))-len(v)//2)%len(v),-1]
                scale = np.std(u,0)
                scale[scale<1e-12] = 1
                def matrix(a):
                    return np.column_stack((np.ones(len(a)), (a-u.mean(0))/scale))
                penalty = np.diag([0]+[sqrt(10)]*u.shape[1])
                design = np.vstack([matrix(u),penalty])
                rhs = np.r_[x[:,-1],np.zeros(len(penalty))]
                beta = np.linalg.pinv(design) @ rhs
                return (np.clip(matrix(v)@beta,0,1)-y[:,-1])**2
            out[key][day] = np.column_stack([evaluate(-1,False),evaluate(-2,False),evaluate(-1,True)])


def spectral(tagdir, archive, out):
    f, rows = trials(tagdir,archive)
    signs, records = defaultdict(list), defaultdict(list)
    def slopes(v):
        return [np.sign(9*(b-a)-v[min(j+5,len(v)-1)]+v[max(j-4,0)]) for j,(a,b) in enumerate(zip(v,v[1:]))]
    for day,_,_,g,spec in rows:
        a,b,c = spec[:3]
        signs[day].append([slopes(row) for row in (a,b,c)])
        j = next(i for i,h in enumerate(f) if h>=7000)
        k = next(i for i,h in enumerate(f) if h>9000)
        def impute(test):
            def subtotal(v):
                return fsum(x for x,h in zip(v,f) if test(h))
            return fsum(b[j:k])*subtotal(c)/subtotal(b)
        near = impute(lambda h:6000<=h<7000 or 9000<h<=10000)
        wide = impute(lambda h: h<7000 or h>9000)
        line = (c[j-1]+c[k])*(k-j)/2
        out['band-repair'][day].append([abs(fsum(c[j:k])-p) for p in (near,line,wide)])
        peaks = [f[v.index(max(v))] for v in (a,b,c)]
        def sd(v):
            mu = fsum(x*h for x,h in zip(v,f))/fsum(v)
            return sqrt(fsum(x*(h-mu)**2 for x,h in zip(v,f))/fsum(v))
        tops = sorted((q for p,q,r in zip(b,b[1:],b[2:]) if p<q>r),reverse=True)
        if len(tops)>1:
            record = [*peaks[:2],sd(a),sd(b),log(float(g[0])),tops[1]/tops[0],abs(peaks[2]-peaks[1])>=2000]
            records['peak-fork'].append((day,record))
        if len(spec)==4:
            x,y,z,w = [fsum(v) for v in spec]
            record = [log(x),log(y),log(z),*map(float,g[:2]),x<y<z,w>max(x,y,z)]
            records['gain-ceiling'].append((day,record))
    regress(records,out)
    for day, v in signs.items():
        n = len(v)
        if n<2:
            continue
        def matches(x,y):
            return fsum(.5 if 0 in (i,j) else int(i==j) for i,j in zip(x,y))/len(x)
        for i,(a,b,c) in enumerate(v):
            other = v[(i-n//2)%n][2]
            out['spectral-rank'][day].append([matches(b,c),matches(b,other),matches(a,c)])


def book(archive,out):
    path = archive/'S120/IPI_dataset.xlsx'
    assert sha256(path.read_bytes()).hexdigest()=='8e54f3e28d422e004c0f9be8ede57bc4be7744584ef63f45cf6561229749927e'
    groups = defaultdict(list)
    with ZipFile(path) as z:
        shared = [''.join(r.itertext()) for r in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        for sheet in range(1,8):
            doc = ET.fromstring(z.read(f'xl/worksheets/sheet{sheet}.xml'))
            for row in doc.find('{*}sheetData')[1:]:
                vals = {}
                for cell in row:
                    s = cell.findtext('{*}v','')
                    vals[cell.get('r')[0]] = shared[int(s)] if cell.get('t')=='s' and s else s
                try:
                    key = int(float(vals['C'])), vals['D'].strip()
                    t = Decimal(vals['E'])
                except (ArithmeticError,ValueError,KeyError):
                    continue
                if not key[1] or not t.is_finite():
                    continue
                ipi = None
                try:
                    v = [Decimal(vals[h]) for h in 'FGH']
                    if all(x.is_finite() and x>0 for x in v):
                        ipi = median(v)
                except (ArithmeticError,ValueError,KeyError):
                    pass
                groups[key].append((t,ipi,sheet))
            del doc
    for (day,_), marks in groups.items():
        if len(set(q[-1] for q in marks))>1:
            continue
        counts = Counter(q[0] for q in marks)
        marks.sort(key=lambda q:q[0])
        for i in range(9,len(marks),10):
            block = marks[i-9:i+1]
            if any(counts[t]>1 or x is None for t,x,_ in block):
                continue
            if max(v[0]-u[0] for u,v in zip(block,block[1:]))>2:
                continue
            d = [abs(v[1]-u[1]) for u,v in zip(block,block[1:])]
            estimates = [mean(sorted(d[:4])[:3]),mean(d[:4]),median(d[:4])]
            out['divided-scatter'][str(day)].append([float(abs(q-mean(d[-4:]))) for q in estimates])


def check(tags, archive, daily):
    out = defaultdict(lambda:defaultdict(list))
    spectral(tags,archive,out)
    book(archive,out)
    with daily.open() as stream:
        observed = {(r['id'],r['date_key']):r for r in csv.DictReader(stream,delimiter='\t')}
    for key, days in sorted(out.items()):
        assert len(days)==sum(k==key for k,_ in observed)
        for day, scores in days.items():
            r = observed[key,day]
            assert int(r['n'])==len(scores)
            ref = [float(r[c]) for c in ('proposal','base1','base2')]
            np.testing.assert_allclose(np.mean(scores,axis=0),ref,rtol=3e-10,atol=1e-11)
        print(key,sum(map(len,days.values())),len(days),'date scores verified')


if __name__=='__main__':
    check(*map(Path,sys.argv[1:4]))
