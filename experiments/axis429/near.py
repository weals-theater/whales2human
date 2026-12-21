"""Independent verification of the control-distance split for #429, bf7fda79.

Local numerical review of @lazarevtill's analysis and @vezmenov's split
(https://github.com/DenisSergeevitch/whales2human/pull/429#issuecomment-7898856670).
Run python -I near.py RETAG_CSV S06_DIRECTORY HEARD_CALL_SHA256
with the manifest from that PR. NumPy and SciPy required.
"""
import csv
import math
import sys
from bisect import bisect_left, bisect_right, insort
from collections import Counter, defaultdict
from fractions import Fraction
from hashlib import sha256
from itertools import accumulate
from pathlib import Path
from statistics import mean

import numpy as np
from scipy.io import loadmat

CUT = {'061b':26830, '078a':35600, '085a':34260, '090b':32485, '106a':30655,
       '106b':32175, '114b':23390, '119a':33470, '119b':31620}
MANIFEST = '04588b69b4dbf1d97138bc87ae0659b9fa3cd0aaf76a6f2285dad32ffb6f58e3'
# Public counts, common-set before and after ranks (%) in each band.
PUBLISHED = {
    3: (131, 14, 603, 22, 63, '54.26 55.00 69.15 63.70'),
    8: (65, 10, 345, 13, 36, '51.90 50.88 68.56 68.61'),
    13: (52, 10, None, None, 30, '53.22 56.78 68.43 64.43')
}


def inputs(table, sensors, pins):
    assert sha256(pins.read_bytes()).hexdigest() == MANIFEST
    files = []
    for line in pins.read_text().splitlines():
        h, name = line.split()
        if name == 'S19A/retag.csv':
            src = table
        else:
            path = Path(name)
            assert path.parent.name == 'S06'
            src = sensors / path.name
            files.append(src)
        assert sha256(src.read_bytes()).hexdigest() == h, src.name
    assert len(files) == 22
    calls = defaultdict(list)
    with table.open(newline='', encoding='utf-8-sig') as f:
        for row, r in enumerate(csv.DictReader(f), 2):
            n = int(r['nClicks'])
            start = float(r['TsTo'])
            end = start + sum(float(r[f'ICI{i}']) for i in range(1, min(41, n)))
            calls[r['Tag'][2:]].append((start, end, r['Focal'], n, row, r['REC']))
    print('Verified manifest', MANIFEST, 'and S19A plus', len(files), 'S06 files')
    return files, calls


def traces(path, tag):
    keys = ('p', 'pitch', 'head', 'roll', 'A')
    mat = loadmat(path, variable_names=[*keys, 'fs'], squeeze_me=True)
    rate = float(mat['fs'])
    x = np.column_stack([mat[k] for k in keys]).astype(float)
    if rate != 10:
        assert rate == 12.5
        old = np.arange(len(x)) / rate
        new = np.arange(int(old[-1]*10)+1) / 10
        for col in (1, 2, 3):
            ok = np.isfinite(x[:, col])
            x[ok, col] = np.unwrap(x[ok, col])
        x = np.stack([np.interp(new, old, v) for v in x.T], axis=1)
    if tag in CUT:
        x = x[:(CUT[tag]-30)*10]
    bad = np.r_[0, np.cumsum(~np.isfinite(x).all(axis=1))]
    # Count missing values in the closed interval [t-13,t+8] at 10 Hz.
    return x, lambda i: 130 <= i < len(x)-80 and bad[i+81] == bad[i-130]


def allocate(tag, records, quiet, data, covered):
    begins = [x[0] for x in records]
    latest = list(accumulate((x[1] for x in records), max))
    wearer = [x[0] for x in records if x[2] == '1.0']
    anchors = []
    for a, end, label, n, row, rec in records:
        if label != '0.0' or n < 3:
            continue
        j = bisect_left(begins, a)
        if j and latest[j-1] >= a-quiet:
            continue
        if bisect_right(wearer, a+8) > bisect_left(wearer, a):
            continue
        if not covered(int(10*a)):
            continue
        if anchors and a-5 <= anchors[-1][0]+8:
            continue
        anchors.append((a, row, rec))
    blocked = [a for a, _, _ in anchors]

    def state(k):
        p = data[k, 0]
        speed = (p - data[k-50, 0])/5
        return p, 1 if speed > .3 else -1 if speed < -.3 else 0

    def suggestions(a):
        p, direction = state(int(10*a))
        for step in range(13, 601):
            for shift in (-step, step):
                t = a+shift
                k = int(10*t)
                if not covered(k):
                    continue
                j = bisect_right(begins, t+8)
                if j and latest[j-1] >= t-quiet:
                    continue
                q, other = state(k)
                if direction != other or abs(p-q) > max(5, p/4):
                    continue
                pos = bisect_left(blocked, t)
                if any(abs(u-t) < 13-1e-6 for u in blocked[max(0, pos-1):pos+1]):
                    continue
                insort(blocked, t)
                yield shift

    # One successful draw per call per round. Even a later rejection for
    # insufficient controls does not release its blocked times for resampling.
    bins = [[] for _ in anchors]
    pools = [suggestions(a) for a, _, _ in anchors]
    for _ in range(8):
        for group, pool in zip(bins, pools):
            shift = next(pool, None)
            if shift is not None:
                group.append(shift)
    for (a, row, rec), steps in zip(anchors, bins):
        if len(steps) >= 2:
            yield a, row, rec, steps


def swing(data, t):
    # Body x axis = Rz(heading) Ry(-pitch) Rx(roll) e_x. Roll drops out.
    # The Euclidean chord between unit vectors strictly increases with
    # their angular separation in [0,pi]. Ranks need neither logs nor degrees.
    def axis(i):
        p, h = data[i, 1:3]
        return math.cos(h)*math.cos(p), math.sin(h)*math.cos(p), math.sin(p)
    k = int(10*t)
    u, v, w = map(axis, (k-80, k, k+80))
    return math.dist(u, v), math.dist(v, w)


def tally(quiet, day, tag, records, data, covered, out):
    bracket = {}
    for a, b, _, _, _, rec in records:
        lo, hi = bracket.get(rec, (a, b))
        bracket[rec] = min(lo, a), max(hi, b)
    for t, row, rec, offsets in allocate(tag, records, quiet, data, covered):
        if quiet == 8 and tag == '090b' and row == 2409:
            assert sorted(offsets) == [-65, 448, 475, 545, 586]
            print('Checked 090b row 2409 comparison offsets')
        before, after = swing(data, t)
        ranks = [[], []]
        incue = inany = 0
        for j in offsets:
            u = t+j
            incue += bracket[rec][0] <= u <= bracket[rec][1]
            inany += any(lo <= u <= hi for lo, hi in bracket.values())
            comp = swing(data, u)
            ranks[int(abs(j)>60)].append(tuple((a>b)+(a>=b) for a,b in zip((before,after), comp)))
        out.append((day, tag, incue, inany, *ranks))


def describe(quiet, results):
    def score(groups):
        return [mean(Fraction(sum(r[i] for r in group), 2*len(group))
                     for group in groups) for i in (0, 1)]
    cases = len(results)
    dates = Counter(r[0] for r in results)
    controls = sum(len(a)+len(b) for *_, a,b in results)
    cue, anyrec = (sum(r[col] for r in results) for col in (2,3))
    nnear = sum(len(r[-2]) for r in results)
    both = [r for r in results if r[-2] and r[-1]]
    print('quiet', quiet, 'calls', cases, 'dates', len(dates), 'tags', len(set(r[1] for r in results)),
          'controls', controls, 'near', nnear, 'far', controls-nnear,
          'bracket cue REC', cue, 'any REC on tag', anyrec)
    print('date counts', dict(sorted(dates.items())))
    overall = score([a+b for *_,a,b in results])
    near = score([r[-2] for r in both])
    far = score([r[-1] for r in both])
    print('all calls before after', *(f'{float(x):.9f}' for x in overall))
    print('both bands', len(both), 'dates', len(set(r[0] for r in both)),
          'near and far controls', *(sum(len(r[i]) for r in both) for i in (-2,-1)))
    print('near before after', *(f'{float(x):.9f}' for x in near))
    print('far before after', *(f'{float(x):.9f}' for x in far))
    print('far minus near before after', *(f'{float(b-a):+.9f}' for a,b in zip(near,far)))
    got = ' '.join(f'{float(x*100):.2f}' for x in near+far)
    print('percentages', got)
    expected = PUBLISHED[quiet]
    check = (cases,len(dates),controls,cue,len(both),got)
    assert all(e is None or e==val for e,val in zip(expected,check)), check
    if quiet == 3:
        assert tuple(round(float(v), 6) for v in overall) == (.615985, .616149)


def main():
    files, calls = inputs(*map(Path, sys.argv[1:]))
    sets = {q:[] for q in PUBLISHED}
    for path in files:
        tag = path.name[5:9]
        day = path.name[2:8]
        recs = sorted(calls[tag])
        assert recs
        data, covered = traces(path, tag)
        for q, out in sets.items():
            tally(q, day, tag, recs, data, covered, out)
        del data, covered
    for q, out in sets.items():
        describe(q, out)
    print('All public split counts and percentages agree at published precision.')


if __name__ == '__main__':
    main()
