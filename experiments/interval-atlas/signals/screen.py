"""Seventeen exploratory diagnostics. No source rows are written.
Run as python3 -IB screen.py TAG_DIR ARCHIVE_DIR [daily.tsv] >results.tsv
"""
from collections import Counter, defaultdict
import csv
from decimal import Decimal as D, InvalidOperation
from hashlib import sha256
from pathlib import Path
import sys
from xml.etree import ElementTree as ET
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
KEYS = [s.split('\t')[0] for s in (HERE/'ideas.tsv').read_text().splitlines()]
assert len(KEYS) == len(set(KEYS)) == 17
BINARY = {8, 10, 13}
HITS = {7, 9, 12, 14}
END = {'061b': 26830, '078a': 35600, '085a': 34260, '106a': 30655, '119a': 33470}
RETAG = '17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856'
SPEC = 'f9a0c5589022eb77c8947ed0b7db4c271ab4d8caa739cacf15fd7b6517ab1c60'
BOOK = '8e54f3e28d422e004c0f9be8ede57bc4be7744584ef63f45cf6561229749927e'


def checked(p, digest):
    if sha256(p.read_bytes()).hexdigest() != digest:
        raise ValueError(p)
    return p


def report(*args):
    print(*args, file=sys.stderr)


def read_tags(data, archive):
    """One selected tag per date. Competing focal views veto either assignment."""
    calls = defaultdict(list)
    with checked(data/'S19A/retag.csv', RETAG).open(encoding='utf-8-sig', newline='') as f:
        for r in csv.DictReader(f):
            n = int(r['nClicks'])
            if r['Focal'] != '1.0' or not 3 <= n <= 41:
                continue
            gaps = [D(r[f'ICI{i}'] or 0) for i in range(1, n)]
            tag = r['Tag'][2:]
            if min(gaps) >= D('.010'):
                calls[tag[:3], n].append((tag, D(r['TsTo']), gaps, r['Whale'], r['codaNUM2018']))
    spectra = {}
    with checked(archive/'S182C/clickspec.csv', SPEC).open(encoding='utf-8-sig', newline='') as f:
        reader = csv.reader(f)
        freq = np.array(next(reader)[2:], float)
        keep = (freq >= 2000) & (freq <= 16000)
        for key, j, *values in reader:
            ix = key, int(j)
            v = np.array(values, float)[keep]
            ok = np.isfinite(v).all() and v.min() >= 0 and v.sum() > 0
            spectra[ix] = v if ok and ix not in spectra else None
    counts = Counter()
    for line in (HERE/'sensors.sha256').read_text().splitlines():
        digest, name = line.split()
        tag = name[5:9]
        events = []
        for (day, n), group in calls.items():
            if day != tag[:3]:
                continue
            for t, s, gaps, whale, key in group:
                if t != tag or whale != '1':
                    continue
                counts['focal'] += 1
                if any(u != t and all(abs(x-y) <= D('.002') for x, y in zip(gaps, h))
                       for u, _, h, _, _ in group):
                    counts['competing'] += 1
                    continue
                spec = [spectra.get((key, i)) for i in range(1, min(4, n)+1)]
                if any(x is None for x in spec[:3]):
                    counts['missing spectrum'] += 1
                    continue
                if spec[-1] is None:
                    spec.pop()
                events.append((s, key, gaps[:2], np.stack(spec)))
        x = loadmat(checked(data/'S06'/name, digest), squeeze_me=True,
                    variable_names=['fs', 'A', 'M', 'p', 'pitch', 'roll', 'head'])
        assert x['fs'] == 10
        yield tag, x, freq[keep], sorted(events, key=lambda v:(v[0], v[1]))
    report('wearer eligibility', dict(counts))


def panel(x, i):
    """Compute six targets without mixing adjoining windows."""
    a, m, p = (x[k][i:i+41] for k in ('A', 'M', 'p'))
    amag, mmag = [np.linalg.norm(z, axis=1) for z in (a, m)]
    if min(amag.min(), mmag.min()) <= 0:
        return None
    cosines = (a*m).sum(1) / (amag*mmag)
    eig = np.linalg.eigvalsh(np.cov(a.T))
    work = (np.diff(a, axis=0)**2).sum(1)
    if min(eig.sum(), work.sum()) <= 0:
        return None
    return [abs(np.diff(amag)).max(), cosines.std(), max(0, eig[0])/eig.sum(),
            abs(np.diff(p, n=2)).mean(), work[:10].sum()/work.sum(),
            np.linalg.norm((m/mmag[:, None]).mean(0))]


def sensor_rows(tag, x, t):
    i = int(t*10)
    if i < 40 or i+41 >= 10*(END.get(tag, np.inf)-30):
        return None
    base = []
    for k in ('p', 'head', 'roll', 'pitch', 'A', 'M'):
        v = x[k][i-40:i+42]
        if len(v) != 82 or not np.isfinite(v).all():
            return None
        if v.ndim == 1:
            a = v[:41]
            if k != 'p':
                a = np.unwrap(a)
            base.extend((a[-1], a[-1]-a[0], abs(np.diff(a)).sum()))
    before, after = panel(x, i-40), panel(x, i+1)
    return None if before is None or after is None else (base+before, after)


def centered_sign(x):
    smooth = np.convolve(np.pad(x, 4, mode='edge'), np.ones(9)/9, mode='valid')
    return np.sign(np.diff(x-smooth))


def hit(x, y):
    return (1+np.mean(x*y))/2


def rotate(v):
    return np.roll(v, len(v)//2, axis=0)


def spectral_tests(data, archive, raw, models):
    for tag, x, f, events in read_tags(data, archive):
        signs, normed = [], []
        for s, _, gaps, spec in events:
            total = spec.sum(1)
            unit = spec / total[:, None]
            a, b, c = unit[:3]
            centroid = unit @ f
            width = np.sqrt((unit*(f-centroid[:, None])**2).sum(1))
            movement = sensor_rows(tag, x, s+sum(gaps))
            if movement:
                base, targets = movement
                base.append(np.log(float(sum(gaps))))
                cues = [abs(centroid[2]-centroid[0]), width[2]-width[0],
                        abs(np.log(float(gaps[0]/gaps[1]))), (a-c)[f < 6000].sum(),
                        total[0]-total[2], b@c/(np.linalg.norm(b)*np.linalg.norm(c))]
                for k, (y, cue) in enumerate(zip(targets, cues)):
                    models[k].append((tag, base+[cue], y))

            # Fill a missing band using only the retained flanks at mark three.
            notch = (f >= 7000) & (f <= 9000)
            flanks = (~notch) & (f >= 6000) & (f <= 10000)
            ref, truth = spec[1:3]
            if ref[flanks].sum() > 0 and ref[~notch].sum() > 0:
                def fill(mask):
                    return ref[notch].sum()*truth[mask].sum()/ref[mask].sum()
                interp = np.interp(f[notch], f[~notch], truth[~notch]).sum()
                raw[6][tag].append(abs(np.array([fill(flanks), interp, fill(~notch)])-truth[notch].sum()))

            normed.append([a, b, c])
            maxima = b[1:-1][(b[1:-1] > b[:-2]) & (b[1:-1] > b[2:])]
            if len(maxima) >= 2:
                peaks = f[np.argmax(unit, axis=1)]
                lo, hi = sorted(maxima)[-2:]
                feats = [*peaks[:2], *width[:2], np.log(float(gaps[0])), lo/hi]
                models[8].append((tag, feats, abs(peaks[2]-peaks[1]) >= 2000))
            signs.append([centered_sign(row) for row in (a, b, c)])
            if len(total) == 4:
                feats = [*np.log(total[:3]), *map(float,gaps), total[0] < total[1] < total[2]]
                models[10].append((tag, feats, total[3] > total[:3].max()))
            hole = (b[:-2]+b[2:])/2-b[1:-1]
            if hole.max() > 0:
                j = 1+hole.argmax()
                raw[11][tag].append(abs(np.array([a[j], b[j], (b[j-1]+b[j+1])/2])-c[j]))

        if len(signs) > 1:
            for (a,b,c), other in zip(signs, rotate(signs)):
                raw[9][tag].append([hit(b,c), hit(b,other[2]), hit(a,c)])
        if normed:
            raw[7][tag] = normed

    # Classifying the two frequency orientations by squared Euclidean distance.
    templates = raw.pop(7)
    for tag, group in templates.items():
        train = np.mean(np.concatenate([v for d, v in templates.items() if d!=tag]), axis=(0,1))
        for a,b,c in group:
            def orient(ref):
                diff = ((ref-c[::-1])**2).sum()-((ref-c)**2).sum()
                return .5 + .5*np.sign(diff)
            raw[7][tag].append([orient((a+b)/2), orient(train), orient(b)])


def recordings(archive):
    seen = defaultdict(set)
    series = defaultdict(list)
    def number(s):
        try:
            v = D(s)
        except InvalidOperation:
            return None
        return v if v.is_finite() else None

    with ZipFile(checked(archive/'S120/IPI_dataset.xlsx', BOOK)) as z:
        names = [''.join(node.itertext()) for node in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        for i in range(1,8):
            with z.open(f'xl/worksheets/sheet{i}.xml') as sheet:
                for _, row in ET.iterparse(sheet):
                    if not row.tag.endswith('}row') or row.get('r')=='1':
                        continue
                    cols = {}
                    for c in row:
                        v = c.findtext('{*}v', '')
                        cols[c.get('r')[0]] = names[int(v)] if v and c.get('t')=='s' else v
                    row.clear()
                    day, mark, *ipi = [number(cols.get(k,'')) for k in 'CEFGH']
                    file = cols.get('D','').strip()
                    if day is not None and file and mark is not None:
                        key = (int(day), file)
                        seen[key].add(i)
                        valid = all(v is not None and v>0 for v in ipi)
                        series[key].append((mark, ipi if valid else None))
    report('workbook keys',len(series),'multi-sheet',sum(len(v)>1 for v in seen.values()))
    for key, rec in sorted(series.items()):
        if len(seen[key]) > 1:
            continue
        count = Counter(t for t, _ in rec)
        yield key[0], [(t, v if count[t]==1 else None) for t,v in sorted(rec, key=lambda q:q[0])]


def max_share(x):
    # Split numerical ties to one trillionth of a millisecond.
    wins = np.round(x,12)==np.round(x,12).max(axis=-1, keepdims=True)
    return wins/wins.sum(axis=-1, keepdims=True)


def split_votes(v):
    diff = [abs(v[:,:j].mean(1)-v[:,j:].mean(1)) for j in range(2,7)]
    return max_share(np.stack(diff,axis=1))


def pulse_tests(archive, raw, models):
    cases = defaultdict(lambda:defaultdict(list))
    totals = Counter()
    for day, series in recordings(archive):
        for n in (3, 4, 6, 8, 10):
            totals[n] += len(series)//n
            for i in range(0, len(series)-n+1, n):
                t, v = zip(*series[i:i+n])
                gaps = [b-a for a,b in zip(t,t[1:])]
                if all(v) and min(gaps)>0 and max(gaps)<=2:
                    cases[n][day].append((v, gaps))
    report('full blocks before exclusions', dict(totals))
    for n, days in cases.items():
        for day, rows in days.items():
            values, deltas = zip(*rows)
            v = np.asarray(values, float)
            gaps = np.asarray(deltas,float)
            phase, cep, auto = v.transpose(2,0,1)
            if n==6:
                corrupted = phase[:,None,:]+.1*np.eye(6)[None,:,:]
                dev = corrupted-(cep+auto)[:,None,:]/2
                def localize(y):
                    return np.diagonal(max_share(abs(y)), axis1=1, axis2=2).mean(1)
                def center(y):
                    return y-np.median(y,axis=2,keepdims=True)
                scores = [localize(q) for q in (center(dev), dev, center(corrupted))]
            elif n==4:
                spreads = np.ptp(v,axis=2)
                for d, interval, p, spread in zip(deltas, gaps, phase, spreads):
                    features = [*interval[:2], p[2], *spread[:3]]
                    models[13].append((day, features, d[2]>2*d[1]))
                continue
            elif n==8:
                if len(rows)<2:
                    continue
                a,b,c,m = [split_votes(x) for x in (phase, cep, auto, (cep+auto)/2)]
                scores = [(a*z).sum(1) for z in (m,b,c,rotate(m))]
            elif n==3:
                a,y,b = np.median(v,axis=2).T
                g,h = gaps.T
                close = np.where(g<h, a, np.where(h<g,b,(a+b)/2))
                scores = [abs(y-q) for q in ((a*h+b*g)/(g+h), (a+b)/2, close)]
            else:
                steps = abs(np.diff(np.median(v,axis=2), axis=1))
                old, target = steps[:,:4], steps[:,5:].mean(1)
                trimmed = (old.sum(1)-old.max(1))/3
                scores = [abs(target-q) for q in (trimmed, old.mean(1), np.median(old,axis=1))]
            raw[{6:12,8:14,3:15,10:16}[n]][day] = np.stack(scores,axis=1)


def fit_score(k, cases, raw):
    days, x, y = [np.array(v) for v in zip(*cases)]
    x, y = x.astype(float), y.astype(float)
    slopes = {}
    for date in np.unique(days):
        test = days==date
        train = ~test
        mu, sd = x[train].mean(0), x[train].std(0)
        sd[sd<1.e-12] = 1
        z = (x-mu)/sd
        offset = y[train].mean()
        v = y[train]-offset
        def fit(a):
            p = 10*np.eye(a.shape[1])
            beta = np.linalg.solve(a.T@a+p, a.T@v)
            check = np.linalg.lstsq(np.vstack([a,np.sqrt(p)]),
                                    np.r_[v,np.zeros(a.shape[1])], rcond=None)[0]
            np.testing.assert_allclose(beta, check, rtol=1e-7, atol=1e-9)
            return beta
        slope = fit(z[train])
        base = fit(z[train,:-1])
        shifted = z[test].copy()
        shifted[:,-1] = rotate(shifted[:,-1])
        pred = offset + np.column_stack([z[test]@slope, z[test,:-1]@base, shifted@slope])
        if k in BINARY:
            pred = np.clip(pred,0,1)
        raw[k][date] = abs(pred-y[test,None])**(2 if k in BINARY else 1)
        slopes[date] = slope[-1]
    if k in BINARY:
        report(KEYS[k], 'positives', int(y.sum()), 'n',len(y))
    return slopes, (min(y.sum(),len(y)-y.sum()) if k in BINARY else None)


def summarize(k, by_day, slope, minority, daily):
    days = sorted(by_day)
    label = KEYS[k]
    n, d = sum(map(len,by_day.values())), len(days)
    means = np.stack([np.mean(by_day[day],axis=0) for day in days])
    assert np.isfinite(means).all()
    for day, row in zip(days, means):
        if daily:
            cells = [label, day, len(by_day[day]), *[f'{q:.12g}' for q in row]]
            if len(row)==3:
                cells.append('')
            cells.append(f'{slope[day]:.12g}' if slope else '')
            print(*cells,sep='\t',file=daily)
    dif = (means[:,:1]-means[:,1:])*(1 if k in HITS else -1)
    delta = dif.mean(0)
    drop = (dif.sum(0)-dif)/max(1,d-1)
    main = delta[:1] if slope else delta
    coef = np.mean(list(slope.values())) if slope else 1
    if d<5 or n<30 or (minority is not None and minority<10):
        verdict = 'открыта'
    elif main.min()<=0 or coef<=0:
        verdict = 'отклонена'
    elif drop.min()<=0:
        verdict = 'открыта'
    else:
        verdict = 'кандидат'
    metric = 'Брайер' if k in BINARY else ('Доля совпадений' if k in HITS else 'MAE')
    fmt = lambda x:f'{x:.7g}'
    scores = list(map(fmt,means.mean(0)))
    other = ' и '.join(scores[1:])
    score = f'{n} случаев, {d} дат. {metric} {scores[0]} против {other}.'
    wins = np.sum(np.min(dif,axis=1)>0)
    comment = f'Лучше всех сравнений на {wins}/{d} датах. Минимальный выигрыш при пропуске даты {fmt(drop.min())}.'
    if slope:
        comment += f' Коэффициент {fmt(coef)}. Последняя база со сдвигом.'
    print(label,score,verdict,comment,sep='\t')


def run(data, archive, daily=None):
    raw = defaultdict(lambda:defaultdict(list))
    models = defaultdict(list)
    if daily:
        print('id\tdate_key\tn\tproposal\tbase1\tbase2\tbase3\tslope', file=daily)
    spectral_tests(data, archive, raw, models)
    pulse_tests(archive,raw,models)
    for k in range(17):
        slope, minority = fit_score(k, models[k],raw) if k in models else ({},None)
        summarize(k, raw[k], slope, minority,daily)


if __name__ == '__main__':
    if len(sys.argv)==4:
        with Path(sys.argv[3]).open('w',encoding='utf-8') as out:
            run(Path(sys.argv[1]),Path(sys.argv[2]),out)
    else:
        run(Path(sys.argv[1]),Path(sys.argv[2]))
