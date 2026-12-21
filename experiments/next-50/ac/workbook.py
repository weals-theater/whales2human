"""Three further S120 tests, using the pinned workbook outside the checkout."""
from collections import Counter, defaultdict
from decimal import Decimal as D, InvalidOperation
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
from statistics import median
import numpy as np
import sys

PINS = {'S120/IPI_dataset.xlsx': '8e54f3e28d422e004c0f9be8ede57bc4be7744584ef63f45cf6561229749927e'}

def check(root, name):
    path = root/name
    if sha256(path.read_bytes()).hexdigest() != PINS[name]:
        raise ValueError(name)
    return path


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


def summary(name, by_day):
    if not by_day:
        print(name, 'no rows')
        return
    matrix = np.stack([np.mean(v, axis=0) for _,v in sorted(by_day.items())])
    print(name,'size dates',sum(map(len,by_day.values())),len(by_day),'means',matrix.mean(0))
    if len(by_day)>1:
        d = matrix[:,:1]-matrix[:,1:]
        omit = (d.sum(0)-d)/(len(d)-1)
        print('first minus others omission', omit.min(0), omit.max(0), 'wins for higher', (d>0).sum(0))
        ix = np.random.default_rng(34).integers(len(d), size=(10000,len(d)))
        print('paired date draws 2.5%-97.5%', np.quantile(d[ix].mean(1), [.025,.975], axis=0))


def run(root):
    scores = defaultdict(lambda:defaultdict(list))
    for (day,name),series in book(root):
        def blocks(n):
            for i in range(0,len(series)-n+1,n):
                times,vals = zip(*series[i:i+n])
                if all(vals) and all(b-a<=2 for a,b in zip(times,times[1:])):
                    yield vals,max(b-a for a,b in zip(times,times[1:]))
        for v,gap in blocks(8):
            phase,cep,ac = zip(*v)
            avg = [(x+y)/2 for x,y in zip(phase,ac)]
            hits = []
            for ref in (avg,phase,ac):
                table = []
                for j in range(3):
                    # Observed 6-item packet of the shifted estimator is matched
                    # to one of three in-range starts in the unshifted reference.
                    err = [median([abs(cep[j+i]-ref[t+i]) for i in range(6)]) for t in range(3)]
                    table.append(float(err[j]==min(err))/err.count(min(err)))
                hits.append(table)
            scores['method-shift'][day].append(np.mean(hits,axis=1))
            scores['method-shift false'][day].append(1-np.asarray(hits)[:,1])
        for v,gap in blocks(5):
            first = v[:3]
            target = median([x for row in v[3:] for x in row])
            preds = (median(map(median,zip(*first))),median(map(median,first)),
                     median([x for row in first for x in row]))
            err = [float(abs(q-target)) for q in preds]
            scores['median-drift'][day].append(err)
            if gap<=1:
                scores['median-drift short'][day].append(err)
        for v,gap in blocks(2):
            scores['raw'][day].append(tuple(b-a for a,b in zip(*v)))
    n,k = 0,0
    for day,rows in scores.pop('raw').items():
        def success(x,y):
            return .5 if not x or not y else float(x*y>0)
        agree = [success(phase,cep) for phase,cep,ac in rows if cep*ac>0]
        n += len(rows)
        k += len(agree)
        if not agree:
            continue
        result = [np.mean(agree)]
        for idx in (1,2):
            order = sorted(rows,key=lambda row:-abs(row[idx]))
            wins = [success(row[0],row[idx]) for row in order]
            # Split ties at the reference selection boundary.
            threshold = abs(order[len(agree)-1][idx])
            above = [s for row,s in zip(order,wins) if abs(row[idx])>threshold]
            tie = [s for row,s in zip(order,wins) if abs(row[idx])==threshold]
            result.extend([np.mean(wins),(sum(above)+np.mean(tie)*(len(agree)-len(above)))/len(agree)])
        scores['sign-agree'][day].append(result)
    print('sign-agree eligible, retained',n,k)
    for key,data in scores.items():
        summary(key,data)


if __name__=='__main__':
    run(Path(sys.argv[1]))
