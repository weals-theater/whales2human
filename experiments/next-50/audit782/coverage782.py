"""Metadata and collision audit only. Run with the external directory of original data as argument."""
from collections import Counter,defaultdict
import csv,datetime as dt
from decimal import Decimal
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile
import sys
import xml.etree.ElementTree as ET
from openpyxl import load_workbook
root=Path(sys.argv[1])
def checked(path,sha):
    p=root/path
    assert sha256(p.read_bytes()).hexdigest()==sha
    return p
def read(path,sha):
    with checked(path,sha).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
pac=read('pacific_coda_data.csv','96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf')
dom=read('DominicaCodas.csv','53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45')
gal=read('codasp.galapagos.20260423.csv','7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d')
med=read('data_MedSpermWhales_AnalysedCodas.csv','67148f6eed6d8373755eabe9409941e4fc033d34c365949d3a77897f5ebe2d71')
mixed=read('data_MedSpermWhales_MedCarib_AnalysedCodas.csv','a8298ae9d3523b4f6e05d7b24298bcab36c615313597df7941d046e7c7fe2ebd')
calls=checked('calls.xlsx','0fbb7f496d866284b99a27c052cfd535a8c3b37e035f9a6851c63679c4ff63c8')
groups=checked('groups.docx','a88ea7e59f682472efe14892d858a30d293a53fcc6bdb17561eafcccaed83408')
def key(day,count,fields):
    return (day,count,*(round(Decimal(str(v or 0)),3) for v in fields))
def info(label,rows):
    dates={k[0] for k in rows}
    print(label,len(rows),len(dates),len({d.year for d in dates}),min(dates),max(dates))
    if label!='S02':
        print(' S02 matched dates and short keys',len(dates&{k[0] for k in P}),sum((Counter(k[:4] for k in rows)&Counter(k[:4] for k in P)).values()))
P=[]
for r in pac:
    try:d=dt.date.fromisoformat(r['date'])
    except ValueError: continue
    P.append(key(d,int(r['nclicks']),[r['ICI1'],r['ICI2']]))
info('S02',P)
D=[key(dt.datetime.strptime(r['Date'].replace('-','/'),'%d/%m/%Y').date(),int(r['nClicks']),[r[f'ICI{i}'] for i in range(1,10)]) for r in dom]
info('S01',D)
print('clans',Counter(r['Clan'] for r in dom),'unique type labels',len({r['CodaType'] for r in dom}),len({r['CodaType'] for r in dom if 'NOISE' not in r['CodaType']}))
G=[key(dt.datetime.strptime(r['date'],'%Y%m%d').date(),1+sum(bool(r[f'ICI{i}']) for i in range(1,26)),[r['ICI1'],r['ICI2']]) for r in gal]
info('S03',G)
M=[key(dt.date(int(r['year']),int(r['month']),int(r['day'])),int(r['nclicks']),[r['ICI1'],r['ICI2']]) for r in med]
info('MED',M)
print('mixed',Counter(r['origin'] for r in mixed))
print('med unique rows and unique keys',len({tuple(r.values()) for r in med}),len({(r['grpvar'],r['file'],r['codanum']) for r in med}))
print('med dialect location',Counter((r['dialectname'],r['loc']) for r in med))
book=load_workbook(calls,read_only=True,data_only=True)
for sh in book:
 print(sh.title,sh.max_row,sh.max_column,[s for s in next(sh.values) if s and not s.startswith('ICI')])
V=[]
locations=Counter()
place=defaultdict(Counter)
miss=0
for r in book['FULL'].iter_rows(min_row=2,values_only=True):
    place[r[6]][r[9]]+=1
    locations[r[9]]+=1
    try:day=dt.date(*map(int,r[6:9]))
    except (ValueError,TypeError):
        miss+=1
        continue
    V.append((key(day,int(r[12]),r[14:23]),r[9]))
print('S28V missing dates',miss,'geographies',locations)
info('S28V',[k for k,v in V])
print('multiple named locations excluding CAR, missing',sorted((k,sorted(set(v)-{None,'CAR'})) for k,v in place.items() if len(set(v)-{None,'CAR'})>=2))
vc=Counter(k for k,v in V)
dc=Counter(D)
matches=[(k,v) for k,v in V if vc[k]==dc[k]==1 and k[1]>=3 and k[1]<=10]
print('strict one-to-one S01 / S28V, date count and all nine rounded ICI fields',len(matches),Counter(v for k,v in matches))
rootdoc=ET.fromstring(ZipFile(groups).read('word/document.xml'))
print('supplement tables (incl. header)',[len(t.findall('{*}tr')) for t in rootdoc.findall('.//{*}tbl')])
by_rec=defaultdict(Counter)
for r in book['FULL'].iter_rows(min_row=2,max_col=10,values_only=True):
 by_rec[r[1]][r[9]]+=1
print("CAR also DOM on REC",sum(v['CAR'] for v in by_rec.values() if v['DOM']),sum(bool(v['CAR']) for v in by_rec.values()))
by_day=defaultdict(Counter)
for k,v in V:by_day[k[0]][v]+=1
print("CAR also DOM same date",sum(v['CAR'] for v in by_day.values() if v['DOM']))
print("cross-document duplicate signs",Counter(r['loc'] for r in mixed if r['origin']=='VachonEtAl-2022'))
