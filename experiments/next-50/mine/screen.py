"""Read the pinned S06 and S19A releases. Times in seconds, angles in radians."""
from collections import defaultdict
from decimal import Decimal as D
from hashlib import sha256
from pathlib import Path
import csv
import sys

import numpy as np
from scipy.io import loadmat

TAGS = '106a 114a 119a 061b 078a 085a 090a 091a 097a 100a 103a 115b'.split()
END = {'061b': 26830, '078a': 35600, '085a': 34260, '106a': 30655, '119a': 33470}


def verify(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(path)
    return path


def sources(root):
    path = verify(root/'S19A/retag.csv',
                  '17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856')
    tags = defaultdict(list)
    with path.open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            tags[r['Tag'][2:]].append((D(r['TsTo']), r))
    pins = root/'experiments/translator/sensors.sha256'
    for line in pins.read_text().splitlines():
        digest, name = line.split()
        tag = name[5:9]
        if tag not in TAGS:
            continue
        x = loadmat(verify(root/'S06'/name, digest), squeeze_me=True,
                    variable_names=['fs', 'p', 'head', 'pitch', 'roll', 'Mw'])
        assert x['fs'] == 10
        end = min(min(len(x[k]) for k in ('head', 'pitch', 'roll', 'p')) / 10,
                  END.get(tag, 1e10) - 30)
        day = sorted(tags[tag], key=lambda z: z[0])
        a, b = [[s for s, r in day if r['Focal'] == role] for role in ('0.0', '1.0')]
        yield tag, x, day, a, b, end


from datetime import date
from math import floor
from collections import Counter


def panel(a,i):
    z,p,r,h = [a[k][i:i+61] for k in ("p","pitch","roll","head")]
    yaw = np.unwrap(h)
    bank = np.unwrap(r)
    steps = np.diff(yaw[::10])
    agreement = np.mean(steps*r[:60:10]>0)
    area = abs(p @ np.roll(bank,1) - bank @ np.roll(p,1))/2
    peak = np.argmax(abs(steps))+1
    inside = np.mean(abs(np.angle(np.exp(1j*(yaw[1:]-yaw[0]))))<=np.deg2rad(5))
    chord = max(abs(z-np.linspace(z[0],z[-1],61)))
    active = abs(np.diff(bank)).reshape(6,10).sum(1)>np.deg2rad(5)
    empty = 6-max([0,*list(np.flatnonzero(active)+1)])
    return [agreement,area,peak,inside,chord,empty]


def movement(root):
    for tag, x, rows, _, b, end in sources(root):
        past = []
        for s, r in rows:
            if int(r['nClicks']) < 4 or s < 0:
                continue
            g = [D(r[f'ICI{i}'] or 0) for i in (1, 2, 3)]
            if min(g) < D('0.010'):
                continue
            q = s+sum(g)
            if r['Focal'] == '1.0':
                past.append((s, q))
                continue
            if r['Focal'] != '0.0' or s < 8 or float(q)+8.2 >= end:
                continue
            if any(s-1 <= u <= q for u in b):
                continue
            ref = next(((u, t) for u, t in reversed(past) if s-u <= 60 and t < s), None)
            if ref is None:
                continue
            u, t = ref
            j = int(q*10)
            pre,post = panel(x,j-60),panel(x,j+1)
            base = [float(q-u),np.log(float(t-u))]
            for key in ('p','pitch','roll','head'):
                a = x[key][j-60:j+1]
                diff = np.diff(np.unwrap(a) if key in ('roll','head') else a)
                base.extend([a[-1],diff.sum(),abs(diff).sum()])
            u1,u2,u3 = np.log(np.array(g,dtype=float))
            delta = abs(np.log(float((q-s)/(t-u))))
            cues = [u1-u3,abs(u2-(u1+u3)/2),u3-u1,-delta,u1-u3,delta]
            for k in range(6):
                features = [*base,pre[k],cues[k]]
                if np.isfinite([*features,post[k]]).all():
                    yield k,tag,features,post[k]


def predict(x, y, v):
    scale = x.std(axis=0)
    scale[scale==0] = 1
    a, b = [(mat-x.mean(axis=0))/scale for mat in (x,v)]
    eye = np.eye(x.shape[1])
    beta = np.linalg.solve(a.T@a+eye, a.T@(y-y.mean()))
    other = np.linalg.lstsq(np.vstack((a,eye)), np.r_[y-y.mean(),np.zeros(len(eye))],rcond=None)[0]
    assert np.allclose(beta,other,atol=1e-9,rtol=1e-9)
    return b@beta+y.mean(), beta[-1]


def group(rows,k):
    out = defaultdict(list)
    for r in rows:
        out[r[k]].append(r)
    return out


def med(root):
    path = verify(root/'data_MedSpermWhales_AnalysedCodas.csv',
                  '67148f6eed6d8373755eabe9409941e4fc033d34c365949d3a77897f5ebe2d71')
    regions = defaultdict(list)
    with path.open(encoding='utf-8-sig') as stream:
        for row in csv.DictReader(stream):
            typ = row['codatype']
            if row['nclicks']!='4' or typ in ('','NA'):
                continue
            when = date(*(int(row[k]) for k in ('year','month','day')))
            xy = tuple(floor(D(row[k])*4) for k in ('lat','long'))
            x = np.array([float(row[k]) for k in ('ICI1','ICI2','ICI3')])
            if min(x)>0:
                regions[row['loc']].append((when.year,when,xy,typ,x))
    log = np.log
    def gaps(calls):
        return np.array([c[-1] for c in calls])
    def mad(a):
        return np.median(abs(a-np.median(a)))
    def rhythm(calls):
        g = gaps(calls)
        return np.median(abs(log(g[:,0]/g[:,1])))
    def share(g):
        return np.mean(g[:,2]/g.sum(1))
    def leader(calls):
        c = Counter(r[3] for r in calls)
        w = min(c,key=lambda k:(-c[k],k))
        return w,c[w]/len(calls)
    for loc,calls in regions.items():
        assert loc in ('BAL','HEL')
        days = group(calls,1)
        years = group(calls,0)
        def fold(y):
            return 'fit' if loc=='BAL' else str(y)
        for year,nxt in zip(sorted(years),sorted(years)[1:]):
            current = group(years[year],3)
            other = group(years[nxt],3)
            for typ,rows in sorted(current.items()):
                if len(rows)<3:
                    continue
                g = gaps(rows)
                past = np.median(log(g.sum(1)))
                base = [log(len(rows)), log(len(years[year])),len(rows)/len(years[year]),past]
                later = other[typ]
                yield 6,fold(year),[*base,share(g)],len(later)/len(years[nxt])
                if len(later)<3:
                    continue
                h = gaps(later)
                x,y,z = log(g).T
                yield 7,fold(year),[*base,mad(z),mad(y-x)],mad(log(h[:,2]))
                yield 8,fold(year),[*base,mad(log(g.sum(1))),np.mean(y-(x+z)/2)],abs(np.median(log(h.sum(1)))-past)
        for day,nxt in zip(sorted(days),sorted(days)[1:]):
            for cell,items in sorted(group(days[day],2).items()):
                outside = [c for c in days[nxt] if c[2]!=cell]
                if not outside:
                    continue
                for typ,rows in sorted(group(items,3).items()):
                    if len(rows)<3:
                        continue
                    g = gaps(rows)
                    other = any(c[2]!=cell and c[3]==typ for c in days[day])
                    yield 9,fold(day.year),[log(len(rows)),log(len(items)),len(rows)/len(items),
                         np.median(log(g.sum(1))),int(other),mad(log(g[:,0]))],float(any(r[3]==typ for r in outside))
        visits = sorted(d for d in days if len(days[d])>=5)
        for day,nxt in zip(visits,visits[1:]):
            now,then = days[day],days[nxt]
            g = gaps(now)
            name,p = leader(now)
            base = [log(len(now)),p,np.median(log(g.sum(1)))]
            yield 10,fold(day.year),[*base,rhythm(now),-share(g)],rhythm(then)
            yield 11,fold(day.year),[*base,len(group(now,3)),np.mean(g[:,1]<g[:,0])],float(leader(then)[0]!=name)


def score(k,rows):
    group = np.array([r[0] for r in rows])
    x = np.array([r[1] for r in rows])
    y = np.array([r[2] for r in rows])
    labels = sorted(set(group)-{'fit'})
    short = len(labels)<5 or sum(group!='fit')<20
    if not labels or (k>=6 and not sum(group=='fit')):
        return 'Нет доступных сравнений.','открыта','Недостаточно записей для переноса.'
    losses, slopes = [],[]
    for tag in labels:
        test = group==tag
        train = ~test if k<6 else group=='fit'
        z = x[test]
        other = z.copy()
        other[:,-1] = np.roll(z[:,-1],-(len(z)//2))
        pred,_ = predict(x[train,:-1],y[train],z[:,:-1])
        both,slope = predict(x[train],y[train],np.vstack([z,other]))
        a,b = np.split(both,2)
        allpred = np.column_stack((pred,a,b))
        binary = k in (9,11)
        errors = (np.clip(allpred,0,1)-y[test,None])**2 if binary else abs(allpred-y[test,None])
        slopes.append(slope)
        losses.append(errors.mean(0))
    hist,cue,rot = np.mean(losses,0)
    gain = np.subtract(*np.array(losses).T[:2])
    beta = np.mean(slopes)
    status = 'открыта'
    if not short:
        if beta<=0 or hist<=cue:
            status='отклонена'
        elif cue<rot and (gain.sum()-gain).min()>0:
            status='кандидат'
    unit = 'Брайер' if binary else 'MAE'
    msg = f'{sum(group!="fit")} случаев, {len(labels)} групп. {unit} {hist:.6f} → {cue:.6f}, сдвиг {rot:.6f}.'
    note = f'Коэффициент {beta:+.6f}. Выигрыш в {sum(gain>0)}/{len(labels)} группах.'
    if k>=6:
        note+=f' Обучение на {sum(group=="fit")} случаях BAL, проверка HEL.'
    if short:
        note+=' Не достигнут минимум наблюдений или групп.'
    return msg,status,note


if __name__=='__main__':
    root = Path(sys.argv[1])
    keys = [row.split('\t')[0] for row in Path(__file__).with_name('ideas.tsv').read_text().splitlines()]
    values = defaultdict(list)
    for fx in movement, med:
        for k,tag,state,y in fx(root):
            values[k].append((tag,state,y))
    for k,key in enumerate(keys):
        print(key,*score(k,values[k]),sep='\t')
