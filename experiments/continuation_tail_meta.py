"""Optional S06 and S81A metadata checks. Never supplies an acoustic mask."""
from collections import Counter, defaultdict
from hashlib import sha256
from math import floor
from pathlib import Path
import sys

import numpy as np
import openpyxl
from scipy.io import loadmat, whosmat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from continuation_tail import read, write, pair, parent, S01, HERE

SHA='88f7651e170b5d067a11f1508b5aa2054669d64722a937ded53b099998f5918d'


def sensors(root,out):
    recorded={}
    meta=[]
    pins={ln.split()[1]:ln.split()[0] for ln in (HERE/'inputs.sha256').read_text().splitlines()}
    for tag,day in parent.DEV.items():
        key='S06/sw'+day[2:4]+'_'+tag+'prh10.mat'
        p=root/key
        if sha256(p.read_bytes()).hexdigest()!=pins[key]:
            raise ValueError(key)
        names=[z[0] for z in whosmat(p)]
        d=loadmat(p,variable_names=['p','fs'],squeeze_me=True)
        assert d['fs']==10
        valid=np.isfinite(d['p'])
        recorded[tag]=valid
        meta.append(dict(tag=tag,file=p.name,variables=' '.join(names),n=len(valid),fs=10,
                         end_pressure_exclusive_s=len(valid)/10,nonfinite=int((~valid).sum())))
    write(out,'sensor_inventory',meta)
    return recorded


def workbook(root):
    p=root/'S81A/Shane_Annotations.xlsx'
    if sha256(p.read_bytes()).hexdigest()!=SHA:
        raise ValueError(p.name)
    book=openpyxl.load_workbook(p,read_only=True,data_only=True,keep_links=False)
    stream=book['AllCodas'].iter_rows(values_only=True)
    keys=next(stream)
    recs=defaultdict(list)
    for i,values in enumerate(stream,2):
        r=dict(zip(keys,values))
        if str(r['REC'])[2:6] not in parent.DEV or r['TsTo'] is None:
            continue
        recs[r['REC']].append((i,float(r['TsTo']),r['Whale'],r['nClicks'],r['ICI1'],r['ICI2']))
    book.close()
    return recs


def alias_check(recs, rows, ws, out):
    short='sw061b00'
    names={'sw061b002','sw061b003','sw061b004'}
    subset=[m for m in rows.values() if m.rec in names]
    edges=[(m,z) for m in subset if len(m.gaps)>=2 for z in recs[short]
           if abs(z[1]-m.start/1e9)<=.001 and z[3]==len(m.gaps)+1 and
           all(x is not None and abs(float(x)-g/1e9)<=.001 for x,g in zip(z[4:],m.gaps[:2]))]
    d1=Counter(m.line for m,z in edges)
    d2=Counter(z[0] for m,z in edges)
    link={m.line:z for m,z in edges if d1[m.line]==d2[z[0]]==1}
    result=[]
    for w in ws:
        if w['rec'] not in names:
            continue
        a,b=rows[int(w['A'])],rows[int(w['B'])]
        aa,bb=link.get(a.line),link.get(b.line)
        mapped=bool(aa and bb and aa[2]==a.role and bb[2]==b.role)
        t,h=float(w['t']),float(w['h'])
        projected=[z for i,z in link.items() if rows[i].rec==w['rec']]
        result.append(dict(A=a.line,rec=a.rec,y=w['y'],included=w['included'],
                           roles_agree=int(mapped),
                           pooled_later=int(any(z[1]>=h for z in recs[short])),
                           projected_later=int(any(z[1]>=h for z in projected)),
                           projected_y=int(any(t<z[1]<=h and z[2]==b.role
                                               for z in projected)) if mapped else 'NA'))
    print('S01 alias rows, workbook rows, mutual links, same role',len(subset),len(recs[short]),
          len(link),sum(rows[i].role==z[2] for i,z in link.items()))
    print('included, pooled_later, projected_later, y, projected_y',
          Counter((r['included'],r['pooled_later'],r['projected_later'],r['y'],
                   r['projected_y']) for r in result))
    write(out,'alias_check',result)


def main(root,out):
    valid=sensors(root,out)
    recs=workbook(root)
    rows={m.line:m for m in pair.read(root/S01,pair.S01)}
    def unique(m):
        hits=[z for z in recs.get(m.rec,[]) if abs(z[1]-m.start/1e9)<=.001
              and z[3]==len(m.gaps)+1 and len(m.gaps)>=2
              and all(x is not None and abs(float(x)-g/1e9)<=.001
                      for x,g in zip(z[4:],m.gaps[:2]))]
        return hits[0] if len(hits)==1 else None
    result=[]
    for w in read(out/'windows.csv'):
        a,b=rows[int(w['A'])],rows[int(w['B'])]
        aa,bb=unique(a),unique(b)
        mapped=bool(aa and bb and aa[2]==a.role and bb[2]==b.role)
        t,h=float(w['t']),float(w['h'])
        v=valid[w['tag']]
        i,j=floor(t*10),floor(h*10)+1
        seq=recs.get(a.rec,[])
        y2=int(any(z[2]==b.role and t<z[1]<=h for z in seq)) if mapped else 'NA'
        later=int(any(z[1]>=h for z in seq)) if seq else 'NA'
        other=[z[0] for name,calls in recs.items() if name[:6]==a.tag and name!=a.rec
               for z in calls if t<z[1]<=h]
        result.append(dict(A=w['A'],rec=a.rec,included=w['included'],y=w['y'],
                     pressure_finite=int(0<=i<j<=len(v) and v[i:j].all()),
                     pressure_past_end=int(j>len(v)),S81A_B=bb[0] if bb else '',
                     S81A_A=aa[0] if aa else '',roles_agree=int(mapped),
                     S81A_y=y2,S81A_later=later,other_REC=' '.join(map(str,other))))
    write(out,'metadata',result)
    alias_check(recs,rows,read(out/'windows.csv'),out)
    print('workbook recs and rows',len(recs),sum(map(len,recs.values())))
    print('included, y, S81A_y, S81A_later, other_REC, pressure_finite')
    print(Counter((r['included'],r['y'],r['S81A_y'],r['S81A_later'],
                   bool(r['other_REC']),r['pressure_finite']) for r in result))


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
