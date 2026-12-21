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


def offset(a, b):
    return abs(np.angle(np.exp(1j*(a-b))))


def panel(x, i, h, v):
    z, p, r, a = [x[k][i:i+61] for k in ('p', 'pitch', 'roll', 'head')]
    vel = np.sign(-np.diff(z[::10]))
    nose = np.sign(np.sin(p[:50:10]))
    course = np.unwrap(a)-a[0]
    side = np.sign(course[abs(course) > np.deg2rad(3)])
    travel = np.abs(np.diff(np.unwrap(r))).reshape(6, 10).sum(axis=1)
    return [offset(a[-1], h), abs(z[-1]-z[0]-6*(z[0]-x['p'][i-10])),
            np.mean((nose == vel[1:]) & (nose != vel[:-1])),
            np.sum(np.diff(side) != 0), abs(p[-1]-v),
            travel.max()/travel.sum() if travel.sum() else 0]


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
            h, v = x['head'][int(u*10)], x['pitch'][int(u*10)]
            label = panel(x, j+1, h, v)
            reply = next((w for w in b if q < w <= q+8), None)
            if reply is not None:
                label[4] = abs(x['pitch'][int(reply*10)]-v)
            pre = panel(x, j-60, h, v)
            state = [np.log(float(t-u)), float(q-u), *pre]
            for key in ('p', 'pitch', 'roll', 'head'):
                a = x[key][j-60:j+1]
                delta = np.diff(np.unwrap(a) if key in ('roll','head') else a)
                state.extend([a[-1], delta.sum(), abs(delta).sum(), delta[-10:].sum()])
            d, e, f = np.log(np.asarray(g, float))
            mismatch = abs(np.log(float((q-s)/(t-u))))
            cues = [mismatch, mismatch, d-f, abs(e-(d+f)/2), mismatch, f-d]
            for k in range(6):
                if (k != 4 or reply is not None) and np.isfinite([*state,cues[k],label[k]]).all():
                    yield k, tag, [*state,cues[k]], label[k]


def table(path, pin):
    with verify(path, pin).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def series(root):
    pins = table(root/'data/manifest.csv',
                 'd261f8e68e5da7cdbdac05dbb1954bf3b6c7809cfb0085ccdbb1efb16068f17d')
    def read(name):
        path = 'data/dswp/buzz_'+name+'.csv'
        return table(root/path, next(r['sha256'] for r in pins if r['path']==path))
    marks = defaultdict(list)
    for row in read('clicks'):
        train = marks[row['event_id']]
        assert int(row['click_index']) == len(train)+1
        train.append(float(row['click_time_from_buzz_start_s']))
    for row in read('events'):
        yield 'fit', (row['deployment_id'],row['dive_id']), int(row['buzz_order_in_dive']), marks[row['event_id']]
    path = verify(root/'sw17_196a_data.mat',
                  '8cd541c121e667bb77ff988c332929bd520c47cedf5d3e270acf3921d006e004')
    for u in loadmat(path, simplify_cells=True)['whale']:
        n = u['buzz_no']
        if not np.isfinite(n):
            continue
        trains = [u['CLbuzz']] if n == 1 else u['CLbuzz']
        assert len(trains) == n
        for j, train in enumerate(trains, 1):
            yield 'test', str(u['dive_no']), j, np.asarray(train).ravel()


def measurements(train):
    x = np.asarray(train)
    x = x-x[0]
    g = np.diff(x)
    m = np.median(g)
    windows = x[4:]-x[:-4]
    best = run = 0
    for valid in abs(g/m-1) <= 0.10:
        run = run+1 if valid else 0
        best = max(best,run)
    y = [best/len(g), np.median(g[:4])/m, x[np.argmin(windows)]/x[-1],
         np.median(x)/x[-1], np.median(abs(np.diff(np.log(g)))),
         float(g[-1] > 2*np.median(g[-6:-1]))]
    z = [x[9]/x[-1], -np.median(g[-4:])/m, min(windows)/(4*m),
         y[3], np.ptp(np.quantile(np.log(g),[.25,.75])), np.log(len(x))]
    return [np.log(x[-1]),np.log(m),np.log(len(x))], y, z


def feeding(root):
    dives = defaultdict(dict)
    for source, dive, j, train in series(root):
        if len(train) >= 10 and np.isfinite(train).all() and np.all(np.diff(train)>0):
            assert j not in dives[source,dive]
            dives[source,dive][j] = measurements(train)
    for (source,dive), events in dives.items():
        for j in sorted(events):
            if j+1 not in events:
                continue
            summary, prev, cue = events[j]
            for k, label in enumerate(events[j+1][1]):
                base = [j,*summary[:(2 if k==5 else 3)]]
                if k != 3:
                    base.append(prev[k])
                yield k+6, ('fit' if source=='fit' else dive), base+[cue[k]], label


def predict(x, y, v):
    scale = x.std(axis=0)
    scale[scale==0] = 1
    a, b = [(mat-x.mean(axis=0))/scale for mat in (x,v)]
    eye = np.eye(x.shape[1])
    beta = np.linalg.solve(a.T@a+eye, a.T@(y-y.mean()))
    other = np.linalg.lstsq(np.vstack((a,eye)), np.r_[y-y.mean(),np.zeros(len(eye))],rcond=None)[0]
    assert np.allclose(beta,other,atol=1e-9,rtol=1e-9)
    return b@beta+y.mean(), beta[-1]


def score(k, rows):
    group = np.array([r[0] for r in rows])
    x = np.array([r[1] for r in rows])
    y = np.array([r[2] for r in rows])
    losses, slopes = [], []
    total = 0
    for g in sorted(set(group)-{'fit'}):
        test = group==g
        train = ~test if k<6 else group=='fit'
        total += test.sum()
        z = x[test]
        alt = z.copy()
        alt[:,-1] = np.roll(z[:,-1], -(len(z)//2))
        hist, _ = predict(x[train,:-1],y[train],z[:,:-1])
        aug, beta = predict(x[train],y[train],np.vstack([z,alt]))
        slopes.append(beta)
        pred = np.column_stack([hist,aug[:len(z)],aug[len(z):]])
        err = (np.clip(pred,0,1)-y[test,None])**2 if k==11 else abs(pred-y[test,None])
        losses.append(err.mean(axis=0))
    base,new,shift = np.mean(losses,axis=0)
    gains = np.subtract(*np.array(losses).T[:2])
    sign = np.mean(slopes)
    stable = (gains.sum()-gains).min()>0
    verdict = 'отклонена' if sign<=0 or base<=new else ('кандидат' if stable and new<shift else 'открыта')
    unit = 'дат' if k<6 else 'погружений'
    label = 'Брайер' if k==11 else 'MAE'
    result = f'{total} случаев, {len(losses)} {unit}. {label} {base:.6f} → {new:.6f}, сдвиг {shift:.6f}.'
    note = f'Коэффициент {sign:+.6f}. Выигрыш в {sum(gains>0)}/{len(losses)} группах.'
    if k==4:
        note += ' Только при следующем вступлении.'
    if k>=6:
        note += f' Обучение на {sum(train)} парах, проверка на одном животном.'
    return result,verdict,note


if __name__=='__main__':
    root = Path(sys.argv[1])
    keys = [row.split('\t')[0] for row in Path(__file__).with_name('ideas.tsv').read_text().splitlines()]
    values = defaultdict(list)
    for fx in movement, feeding:
        for k, group, state, y in fx(root):
            values[k].append((group,state,y))
    for k, key in enumerate(keys):
        print(key,*score(k,values[k]),sep='\t')
