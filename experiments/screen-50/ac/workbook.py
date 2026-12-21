"""S120 calculation.
Python 3.11+ standard library. Usage in work/screen-50/ac:
python3 -IB workbook.py ../../frontier30/inputs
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


def book(root):
    # Same grouping policy as in the inventory.
    def num(s):
        try:
            x = D(s)
            return x if x.is_finite() else None
        except InvalidOperation:
            return None
    groups = defaultdict(list)
    sheets = defaultdict(set)
    with ZipFile(check(root,'S120/IPI_dataset.xlsx')) as z:
        strings = [''.join(v.itertext()) for v in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        for sheet in range(1,8):
            with z.open(f'xl/worksheets/sheet{sheet}.xml') as f:
                for _,r in ET.iterparse(f):
                    if not r.tag.endswith('}row') or r.get('r') == '1':
                        continue
                    d = {}
                    for c in r:
                        s = c.findtext('{*}v','')
                        d[c.get('r')[0]] = strings[int(s)] if s and c.get('t')=='s' else s
                    r.clear()
                    day,t,*est = [num(d.get(k,'')) for k in 'CEFGH']
                    name = d.get('D','').strip()
                    if not name or day is None or t is None:
                        continue
                    key = int(day),name
                    sheets[key].add(sheet)
                    groups[key].append((t,tuple(est) if all(x is not None and x>0 for x in est) else None))
    for key, items in groups.items():
        if len(sheets[key]) > 1:
            continue
        count = Counter(t for t,_ in items)
        yield key, [(t, x if count[t] == 1 else None) for t,x in sorted(items,key=lambda q:q[0])]


from statistics import median
from bisect import bisect_left, bisect_right
import numpy as np


def display(name, data):
    day = np.array([np.mean(a, axis=0) for a in data.values()])
    print(name,'rows',sum(map(len,data.values())),'dates',len(day),'means',np.mean(day,axis=0))
    print(' dates proposed > rival', (day[:, :1] > day[:,1:]).sum(0))
    for i in range(1, day.shape[1]):
        delta = day[:,0]-day[:,i]
        print('  1 minus', i+1, 'mean, leave one date range, CI', delta.mean(),
              min((delta.sum()-delta)/(len(delta)-1)),max((delta.sum()-delta)/(len(delta)-1)),
              np.quantile(np.random.default_rng(3301).choice(delta,(10000,len(day))).mean(1),[.025,.975]))


def leader(c):
    return max(range(3), key=lambda k:(c[k],-k))


def odd(x):
    if not x:
        return None
    d = [abs(a-median(x)) for a in x]
    return d.index(max(d)) if d.count(max(d))==1 else None


def methods(groups):
    dates = sorted({day for (day,_),g in groups.items()
                    if any(x and y and b-a<=2 for (a,x),(b,y) in zip(g,g[1:]))})
    start = dates[2*len(dates)//3]
    train = Counter(odd(x) for (day,_),lst in groups.items() if day in dates and day<start for _,x in lst)
    best = leader(train)
    print('odd-estimator trained on',2*len(dates)//3,'dates, modal method', best, train)
    all_pairs, distinct = defaultdict(list),defaultdict(list)
    total, ties = 0, 0
    for (day,_),lst in groups.items():
        if day not in dates or day<start:
            continue
        cnt, last = Counter(), -2
        for i,((a,x),(b,y)) in enumerate(zip(lst,lst[1:])):
            u,v = odd(x),odd(y)
            if u is not None:
                cnt[u]+=1
            if x is None or y is None or b-a>2:
                continue
            total+=1
            if u is None or v is None:
                ties+=1
                continue
            pred = (v==u, v==leader(cnt), v==best)
            all_pairs[day].append(pred)
            if i>=last+2:
                distinct[day].append(pred)
                last=i
    print('total, ties',total,ties)
    display('odd-estimator all', all_pairs)
    display('odd-estimator disjoint',distinct)


def breaks(groups):
    result = defaultdict(list)
    total,shared=0,0
    for (day,_),lst in groups.items():
        last = -1
        for i in range(2,len(lst)-3):
            if not 2 < lst[i+1][0]-lst[i][0] <= 20:
                continue
            if any(lst[j+1][0]-lst[j][0] >2 for j in [i-2,i-1,i+1,i+2]):
                continue
            if not all(x for _,x in lst[i-2:i+4]):
                continue
            total+=1
            if i-2<=last:
                shared+=1
                continue
            history = [x[1]-x[2] for _,x in lst[:i-2] if x]
            if not history:
                continue
            q = [x[1]-x[2] for _,x in lst[i-2:i+4]]
            y = median(q[3:])
            result[day].append([float(abs(y-v)) for v in (median(q[:3]),D(0),median(history))])
            last=i+3
    print('post-break potential, overlaps dropped',total,shared)
    display('post-break MAE',result)


def harmonic(groups):
    strata=defaultdict(list)
    for key,lst in groups.items():
        for _,x in lst:
            if not x:
                continue
            gap = [abs(x[k-1]-x[k-2]) for k in range(3)]
            if min(gap)>D('.05') or gap.count(min(gap))!=1:
                continue
            k=gap.index(min(gap))
            m=(x[k-1]+x[k-2])/2
            if abs(x[k]-m)>D('.15'):
                strata[key,k].append((m,x[k]))
    full,move=defaultdict(list),defaultdict(list)
    for ((day,_),method),v in strata.items():
        others = sorted(a for m,a in v)
        for m,a in v:
            def bounds(c):
                w = sorted((c[0]*m,c[1]*m))
                first=bisect_left(others,w[0]-D('.05'))
                second=bisect_right(others,w[0]+D('.05'))
                third=bisect_left(others,w[1]-D('.05'))
                fourth=bisect_right(others,w[1]+D('.05'))
                return (fourth-first-max(0,third-second))/len(v)
            def hit(scales):
                return int(any(abs(a-s*m)<=D('.05') for s in scales))
            exact=(D('.5'),D(2))
            ctrl=(hit((D('.45'),D('1.9')))+hit((D('.55'),D('2.1'))))/2
            values=hit(exact),bounds(exact),ctrl
            full[day].append(values)
            if len(v)>1:
                move[day].append(values)
    display('harmonic-gap observed shuffled flanks',full)
    display('harmonic-gap excluding singletons',move)


if __name__=='__main__':
    groups=dict(book(Path(sys.argv[1])))
    methods(groups)
    breaks(groups)
    harmonic(groups)
