"""Structural availability only. No target statistics, no waveform samples, no scores.
Python 3.11+ standard library. Usage in work/screen-50/ac:
python3 -IB coverage.py ../../round31/dom/inputs ../../frontier30/inputs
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


def intervals(r, n):
    if int(r['nClicks']) < n:
        return []
    g = [D(r[f'ICI{i}'] or '0') for i in range(1, n)]
    return g if min(g) >= D('.010') else []


def times(r):
    x = [D(r['TsTo'])]
    for i in range(1, min(41, int(r['nClicks']))):
        d = D(r[f'ICI{i}'] or '0')
        if d <= 0:
            break
        x.append(x[-1]+d)
    return x


def inventory(root):
    for r in rows(root, 'S01/DominicaCodas.csv'):
        if intervals(r, 5):
            add('width-library-train', r['Date'])
    dialog = defaultdict(list)
    for r in rows(root, 'S01/sperm-whale-dialogues.csv'):
        if intervals(r, 5):
            dialog[r['REC'], r['Whale'], int(r['nClicks'])].append(D(r['TsTo']))
    md = {r['codanum']:r for r in rows(root,'S58B/codamd.csv') if r['focal'] == 'True'}
    sp = {r['codanum']:r['autovpkcodastr'] for r in rows(root,'S58B/codasp.csv') if r['focal'] == 'True'}
    shape = Counter((r['codanum'], int(r['clicknum'])) for r in rows(root,'S182C/clickspec.csv'))
    def has(k, n):
        return all(shape[k, i] == 1 for i in range(1, n+1))
    groups, credits = defaultdict(list), defaultdict(list)
    for r in rows(root, 'S19A/retag.csv'):
        tag, n = r['Tag'][2:], int(r['nClicks'])
        g = intervals(r, n) if 2 <= n <= 41 else []
        if r['Focal'] == '1.0' and g:
            credits[tag[:3], n].append((tag, g))
        if tag in TAGS:
            groups[tag].append(r)
    audio_controls, amarks = {}, []
    for tag, calls in groups.items():
        calls.sort(key=lambda r:D(r['TsTo']))
        other = [(D(r['TsTo']),r) for r in calls if r['Focal']=='0.0']
        table = Counter()
        for r in calls:
            n, k, s = int(r['nClicks']), r['codaNUM2018'], D(r['TsTo'])
            if intervals(r, 5):
                rec = (r['REC'], r['Whale'], n)
                if sum(abs(s-u) <= D('.001') for u in dialog[rec]) == 1:
                    add('archive-slip',tag)
            if r['Focal'] != '1.0' or r['Whale'] != '1' or not (3 <= n <= 41):
                continue
            g = intervals(r, n)
            if not g or any(t != tag and max(abs(x-y) for x,y in zip(g,h)) <= D('.002')
                            for t,h in credits[tag[:3], n]):
                continue
            e = times(r)
            if tag == '061b':
                audio_controls[k] = e
            if n >= 5:
                add('width-library', tag)
                if any(s < u < e[4] for u,_ in other):
                    add('entry-room',tag)
            if n >= 4 and all(D(r[f'IPI{i}'] or 0)>0 for i in range(1,5)):
                add('pulse-relax',tag)
                if any(s < u <= e[2] for u,_ in other):
                    add('pulse-relax-exposed',tag)
            if has(k, 3):
                nxt = next(((u,a) for u,a in other if u>e[2]),None)
                if nxt and D('.25') <= nxt[0]-e[2] <= 6 and intervals(nxt[1],3):
                    old = [a for u,a in other if e[2]-10 <= u < e[2]]
                    if (old and old[-1]['Whale']==nxt[1]['Whale'] and intervals(old[-1],3)
                            and times(old[-1])[2] < e[2]):
                        add('broad-reply',tag)
            if k in md and has(k, 3):
                add('manual-flat',tag)
                if md[k]['handv'] in ('a','i'):
                    table[md[k]['handv'], n] += 1
            seq = sp.get(k,'')
            if k in md and md[k]['handv'] in ('a','i') and len(seq)==n and set(seq)==set('ai'):
                if min(seq.count('a'),seq.count('i'))==1:
                    add('minority-edge',tag)
        add('band-link',tag,sum(x//2 for x in table.values()))
        if tag == '061b':
            amarks = [u for _,r in other for u in times(r)]
    files = sha256()
    for n in range(1,1502):
        files.update(sha256((root/'S07'/f'{n}.wav').read_bytes()).digest())
    if files.hexdigest()!='69315b65931c9075e6c6fc0040f745825bfaf19fcbe0377202300ec74f7571ea':
        raise ValueError('S07')
    unique = set()
    for c in sorted(rows(root,'experiments/recipient/wham.csv'), key=lambda z:int(z['clip'])):
        k = c['spectral_ids']
        if c['group'] in unique or k not in audio_controls:
            continue
        e = audio_controls[k]
        if D(c['start_s'])>e[0]-D('.020') or D(c['end_s'])<e[2]+D('.020'):
            continue
        if any(e[0]-D('.020')<=u<=e[2]+D('.020') for u in amarks):
            continue
        with wave.open(str(root/'S07'/c['file'])) as w:
            assert (w.getnchannels(),w.getframerate())==(2,120000)
        unique.add(c['group'])
        if min(e[1]-e[0],e[2]-e[1]) >= D('.020'):
            add('tail-memory', '061b')
            if has(k,3):
                add('audio-index','061b')


def book(root):
    # Key policy follows #632. Count only TOA coverage and validity, no pulse comparisons.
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
                    groups[key].append((t,all(x is not None and x>0 for x in est)))
    for key,items in groups.items():
        if len(sheets[key])>1:
            continue
        day = key[0]
        items.sort()
        count = Counter(t for t,_ in items)
        ok = [v and count[t]==1 for t,v in items]
        add('harmonic-gap',day,sum(ok))
        for i in range(len(items)-1):
            if not ok[i] or not ok[i+1]:
                continue
            gap = items[i+1][0]-items[i][0]
            if gap<=2:
                add('odd-estimator',day)
            if 2<gap<=20 and i>=2 and i+3<len(items) and all(ok[i-2:i+4]):
                if all(items[j+1][0]-items[j][0] <=2 for j in [i-2,i-1,i+1,i+2]):
                    add('post-break',day)


if __name__=='__main__':
    inventory(Path(sys.argv[1]))
    book(Path(sys.argv[2]))
    for k,q in sorted(result.items()):
        print(k,sum(q.values()),'dates',len(q),'largest',max(q.values()))
