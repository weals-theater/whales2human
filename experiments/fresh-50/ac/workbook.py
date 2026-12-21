"""Three S120 tests, using the pinned workbook outside the checkout."""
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


def staircase(rows):
    def flag(boxes):
        # Difference between group means is half the signed difference of sums.
        x, y = boxes
        delta = [sum(rows[k][j] for k in x) - sum(rows[k][j] for k in y) for j in range(3)]
        return [int(delta[0]*v>0 and min(abs(delta[0]),abs(v))>=D('.20')) for v in delta[1:]]
    return np.array([flag(b) for b in [((0,2),(1,3)),((0,1),(2,3)),((0,3),(1,2))]]).T


def choose(groups, result, day):
    # Pair each 2x window with one on either side within recording.
    # Match log background cycle length and relative MAD before examining the endpoint scores.
    selected = set()
    for ix,x,s,err in groups[1]:
        if any(abs(ix-j)<6 for j in selected):
            continue
        picks = [ix]
        errors = [err]
        for k in (0, 2):
            candidates = [(float(np.log(float(u/x)))**2+float(z-s)**2, j, e)
                          for j,u,z,e in groups[k] if all(abs(j-m)>=6 for m in [*selected,*picks])]
            if not candidates:
                break
            _, j, e = min(candidates, key=lambda r:(r[0],r[1]))
            picks.append(j)
            errors.append(e)
        if len(picks)==3:
            result[day].append(errors)
            selected.update(picks)


def run(root):
    fill, clean, register, alt, skip = (defaultdict(list) for _ in range(5))
    before = np.zeros(3,int)
    support = 0
    for (day,name), series in book(root):
        t, v = zip(*series)
        gap = [b-a for a,b in zip(t,t[1:])]
        windows = [[],[],[]]
        earliest = 0
        for i in range(len(series)-2):
            if not all(v[i:i+3]) or max(gap[i:i+2])>2:
                continue
            phase,cep,ac = v[i+1]
            avg = (cep+ac)/2
            pred = v[i][0]+(v[i+2][0]-v[i][0])*gap[i]/(gap[i]+gap[i+1])
            proposed = avg if abs(cep-ac)<=D('.05') else pred
            losses = [float(abs(value-phase)) for value in (proposed,avg,pred)]
            fill[day].append(losses)
            if i >= earliest:
                clean[day].append(losses)
                earliest = i+3
            if i%4==0 and i+3<len(v) and v[i+3] and gap[i+2]<=2:
                primary, check = staircase(v[i:i+4])
                register[day].append(primary)
                alt[day].append(check)
            if i<2 or i+3>=len(v) or not all(v[i-2:i+4]) or max(gap[i-2:i+3])>2:
                continue
            support += 1
            bg = [gap[j] for j in (i-2,i-1,i+1,i+2)]
            m = median(bg)
            r = gap[i]/m
            for k,(lo,hi) in enumerate([(15,17),(19,21),(23,25)]):
                if lo<=10*r<=hi:
                    before[k] += 1
                    mad = median([abs(x-m) for x in bg])/m
                    err = float(abs(median(v[i])-median(v[i+1])))
                    windows[k].append((i,m,mad,err))
        choose(windows,skip,day)
    print('six-mark support, counts by band',support,before)
    for key,d in [('pulse-fill',fill),('pulse-fill-disjoint',clean),('double-register',register),
                  ('double-register-autocorrelation',alt),('skip-diagnosis',skip)]:
        summary(key,d)


if __name__=='__main__':
    run(Path(sys.argv[1]))
