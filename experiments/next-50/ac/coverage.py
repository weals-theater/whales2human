"""Structural availability only. No target statistics, no waveform samples, no scores.
Python 3.11+ with xlrd and soundfile. Usage in work/r35/ac:
python3 -IB coverage.py DOMINICA WORKBOOK MAY EXPERIMENTS
"""
from collections import Counter, defaultdict
from decimal import Decimal as D, InvalidOperation
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile
import csv
import sys
import xlrd
import soundfile as sf

TAGS = '106a 114a 119a 061b 078a 085a 090a 091a 097a 100a 103a 115b'.split()
PINS = {
    'S19A/retag.csv': '17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856',
    'S58B/codamd.csv': 'e3fc6b402eeafa94a168ed215255255ed3d3acbeef2d65abe54312526b42a899',
    'S58B/codasp.csv': '770af6f8057d6b88ccbf18b815015955795cbd7b20ae65733153d28cf117cb5b',
    'S182C/clickspec.csv': 'f9a0c5589022eb77c8947ed0b7db4c271ab4d8caa739cacf15fd7b6517ab1c60',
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
    md = {r['codanum']:r['handv'] for r in rows(root,'S58B/codamd.csv') if r['focal']=='True'}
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
    for tag, calls in groups.items():
        calls.sort(key=lambda r:D(r['TsTo']))
        other = [(D(r['TsTo']),r) for r in calls if r['Focal']=='0.0']
        for r in calls:
            n, k, s = int(r['nClicks']), r['codaNUM2018'], D(r['TsTo'])

            pre = [a for u,a in other if s-10<=u<s and intervals(a,3) and times(a)[2]<s]
            if r['Focal'] != '1.0' or r['Whale'] != '1' or not (3 <= n <= 41):
                continue
            g = intervals(r, n)
            if not g or any(t != tag and max(abs(x-y) for x,y in zip(g,h)) <= D('.002')
                            for t,h in credits[tag[:3], n]):
                continue
            e = times(r)
            if has(k,3):
                add('middle-bridge',tag)
                if md.get(k) in ('a','i') and set(sp.get(k,''))<=set('ai') and len(sp.get(k,''))==n:
                    add('trim-vote',tag)
            if has(k,3) and all(0<D(r[f'IPI{j}'] or 0)<20 for j in (1,2,3)):
                add('ripple-alias',tag)
            if n>=4 and len(sp.get(k,''))==n and set(sp[k])<=set('ai') and all(
               0<D(r[f'IPI{j}'] or 0)<20 for j in (1,2,3,4)):
                add('pulse-switch',tag)
            if pre and max(D(q['TsTo']) for q in calls)>e[2]+8:
                add('two-returns',tag)
            if n>=4 and pre:
                add('midpoint-voice',tag)


def audio(root,manifest):
    pins = {'inputs':'1adef0b722b52b61235717c3a09cc25107e02c18f135b1fc55a821721643c78b',
            'may-audio':'79b905ad4ea01a7eb9f2bc1d3777592b3ef12242848f2f08089458058c8f8a86'}
    stems = set()
    for file,digest in pins.items():
        path=manifest/f'{file}.sha256'
        assert sha256(path.read_bytes()).hexdigest()==digest
        for line in path.read_text().splitlines():
            if 'S04/sw140a' not in line and 'S04/sw143a' not in line:
                continue
            h,name=line.split()
            f=root/name
            assert sha256(f.read_bytes()).hexdigest()==h
            stems.add(f.stem)
    for stem in sorted(stems):
        data=sf.info(root/'S04'/(stem+'.flac'))
        assert data.samplerate==60000 and data.channels==1
        sheet=xlrd.open_workbook(str(root/'S04'/(stem+'.xls'))).sheet_by_index(0)
        for i in range(1,sheet.nrows):
            n,role,_,_,*alltimes=sheet.row_values(i)
            t=[round(q*60000) for q in alltimes if q!='']
            if role not in (0,1) or len(t)!=n or n<3 or min(b-a for a,b in zip(t,t[1:]))<1200:
                continue
            if t[0]<1200 or t[2]+1200>data.frames:
                continue
            for key in ('crest-limit','direct-spread','polarity-run','flatten-cut'):
                add(key,stem[2:5])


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

        gap = [b[0]-a[0] for a,b in zip(items,items[1:])]
        for i in range(0,len(items)-7,8):
            if all(ok[i:i+8]) and max(gap[i:i+7])<=2:
                add('method-shift',day)
        for i in range(0,len(items)-4,5):
            if all(ok[i:i+5]) and max(gap[i:i+4])<=2:
                add('median-drift',day)
        for i in range(0,len(items)-1,2):
            if all(ok[i:i+2]) and gap[i]<=2:
                add('sign-agree',day)


if __name__=='__main__':
    inventory(Path(sys.argv[1]))
    book(Path(sys.argv[2]))
    audio(Path(sys.argv[3]),Path(sys.argv[4]))
    for k,c in sorted(result.items()):
        print(k,sum(c.values()),len(c),max(c.values()))
