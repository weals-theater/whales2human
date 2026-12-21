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


def features(x, idx):
    p = x['p'][idx:idx+61]
    tilt = x['pitch'][idx:idx+61]
    dh = np.diff(np.unwrap(x['head'][idx:idx+61]))
    turn = dh*np.cos((tilt[1:]+tilt[:-1])/2)
    roll = np.abs(np.diff(np.unwrap(x['roll'][idx:idx+61])))
    total = np.abs(turn).sum()
    rise = abs(np.diff(tilt)).sum()
    # Feature units are radians and metres. No threshold learned from the data.
    return np.array([abs(turn.sum())/total if total else 0, np.ptp(tilt),
                     float(rise > total), roll[-20:].sum()/roll.sum() if roll.sum() else 0,
                     max(abs(np.diff(p[::10], n=2))), np.mean(abs(tilt[1:]-tilt[0])),
                     total, rise, roll.sum(), tilt[-1], p[-1], p[-1]-p[0]])


def motion(root):
    for tag, x, rows, a, b, end in sources(root):
        for s, r in rows:
            if r['Focal'] != '0.0' or int(r['nClicks']) < 4 or s < 12:
                continue
            gaps = [D(r[f'ICI{i}'] or 0) for i in (1, 2, 3)]
            q = s+sum(gaps)
            if min(gaps) < D('.010') or float(q)+7 >= end or any(s-1 <= u <= q for u in b):
                continue
            j = int(q*10)
            old, pre, post = [features(x, j+d) for d in (-120, -60, 1)]
            labels = post[:6].copy()
            labels[2] = pre[2] != post[2]
            d, e, f = np.log(np.asarray(gaps, float))
            span = np.log(float(q-s)/3)
            # A decrease in the absolute log-rate change predicts a smaller roll fraction.
            cue = [-abs(e-(d+f)/2), span, abs(f-e), abs(f-e)-abs(e-d), -span, abs(f-d)]
            for k in range(6):
                yield k, (tag, tag), np.r_[old, pre, cue[k]], labels[k]


def table(path, pin):
    verify(path, pin)
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def feeding(root, training):
    pins = table(root/'data/manifest.csv',
                 'd261f8e68e5da7cdbdac05dbb1954bf3b6c7809cfb0085ccdbb1efb16068f17d')
    path = 'data/'+('dswp/buzz_events.csv' if training else 'ceti2024/buzz_features.csv')
    pin, = [r['sha256'] for r in pins if r['path'] == path]
    dives = defaultdict(dict)
    for r in table(root/path, pin):
        tag = r['deployment_id' if training else 'unit_id']
        key = tag, r['dive_id']
        j = int(r['buzz_order_in_dive'])
        assert j not in dives[key]
        fields = ['buzz_duration_s', 'median_click_rate_hz', 'max_click_rate_hz', 'n_clicks',
                  'ramp_up_duration_s', 'avg_depth_m' if training else 'depth_mean_m',
                  'avg_speed_3d_m_s' if training else 'speed_3d_mps',
                  'pre_buzz_vertical_velocity_m_s' if training else 'pre_buzz_vertical_speed_mps']
        dur, med, peak, n, ramp, depth, speed, vertical = [float(r[f] or 'nan') for f in fields]
        dives[key][j] = [np.log(dur), np.log(med), np.log(peak/med), np.log(n), ramp/dur,
                         depth, speed, abs(vertical)]
    for key, items in dives.items():
        for j in sorted(items):
            if j-1 not in items or j+1 not in items:
                continue
            a, b, c = [items[i] for i in (j-1, j, j+1)]
            # Fixed complete-case transfer panel. No test label enters fitting.
            if not np.isfinite([a, b, c]).all():
                continue
            base = [j, *a[:2], *b[:2]]
            cases = [(4, abs(b[5]-a[5]), c[4]),
                     (3, b[2], abs(c[3]-b[3])),
                     (2, -b[6], c[2]), (6, b[4], c[6]),
                     (1, -abs(b[3]-a[3]), int(abs(c[1]-a[1]) < abs(c[1]-b[1]))),
                     (7, b[2], c[7])]
            for k, (i, cue, target) in enumerate(cases, 6):
                hist = [] if i == 1 else [a[i], b[i]]
                if k in (7, 10):
                    hist.append(abs(b[i]-a[i]))
                yield k, key, np.array([*base, *hist, cue]), target


def fold(train, test, binary):
    x = np.stack([r[1] for r in train])
    y = np.array([r[2] for r in train])
    z = np.stack([r[1] for r in test])
    out = np.array([r[2] for r in test])
    other = z.copy()
    buckets = defaultdict(list)
    for i, (key, _, _) in enumerate(test):
        buckets[key].append(i)
    for idx in buckets.values():
        other[idx, -1] = np.roll(z[idx, -1], -(len(idx)//2))
    err = []
    for n in (x.shape[1]-1, x.shape[1]):
        m, s = x[:, :n].mean(0), x[:, :n].std(0)
        s[s == 0] = 1
        u = (x[:, :n]-m)/s
        v = (np.vstack((z[:, :n], other[:, :n]))-m)/s
        beta = np.linalg.solve(u.T @ u + np.eye(n), u.T @ (y-y.mean()))
        pred = y.mean()+v @ beta
        fit = np.vstack((np.c_[np.ones(len(y)), u], np.c_[np.zeros(n), np.eye(n)]))
        check = np.linalg.lstsq(fit, np.r_[y, np.zeros(n)], rcond=None)[0]
        np.testing.assert_allclose(pred, check[0]+v @ check[1:], atol=1e-8)
        predictions = np.split(np.clip(pred, 0, 1 if binary else np.inf), 2)
        if n < x.shape[1]:
            predictions = predictions[:1]
        for p in predictions:
            err.append((p-out)**2 if binary else abs(p-out))
    return np.mean(err, 1), beta[-1]


def run(root):
    alltrain, evaluation = defaultdict(list), defaultdict(list)
    for k, *obs in feeding(root, True):
        alltrain[k].append(obs)
    for source in (motion(root), feeding(root, False)):
        for k, *obs in source:
            evaluation[k].append(obs)
    path = Path(__file__).parent
    keys = [r.split('\t')[0] for r in (path/'ideas.tsv').read_text().splitlines()]
    for k, label in enumerate(keys):
        events = evaluation[k]
        tags = sorted({key[0] for key, _, _ in events})
        records = []
        for t in tags:
            train = alltrain[k] if k >= 6 else [v for v in events if v[0][0] != t]
            test = [v for v in events if v[0][0] == t]
            err, slope = fold(train, test, k in (2, 10))
            records.append([*err, slope])
        a = np.array(records)
        gain = a[:, 0]-a[:, 1]
        worst = (gain.sum()-gain.max())/(len(tags)-1)
        hist, plus, shift, slope = a.mean(0)
        status = 'отклонена' if plus >= hist or slope <= 0 else (
            'кандидат' if plus < shift and worst > 0 else 'открыта')
        amount = f'{len(events)} случаев на {len(tags)} '+('датах' if k < 6 else 'метках')
        if k >= 6:
            amount += f', обучение на {len(train)} тройках'
        metric = 'Брайер' if k in (2, 10) else 'MAE'
        print(label, f'{amount}. {metric} {hist:.6f} → {plus:.6f}, коэффициент {slope:+.6f}.',
              status, f'После сдвига {shift:.6f}. Худший выигрыш при исключении группы {worst:+.6f}.', sep='\t')


if __name__ == '__main__':
    run(Path(sys.argv[1]))
