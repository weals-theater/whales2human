"""Independent audits of the two time measurements, without importing screen or support."""
from collections import defaultdict
from csv import reader
from decimal import Decimal
from hashlib import sha256
from io import TextIOWrapper
from pathlib import Path
from statistics import median
import sys
from zipfile import ZipFile
import math

import rdata

work=Path(sys.argv[1])
def pin(rel,digest):
    p=work/rel
    if sha256(p.read_bytes()).hexdigest()!=digest:
        raise ValueError(rel)
    return p

def check_spill(multiplier):
    path=pin('buzz.zip','2b11e1a81e552916a49a3a494ad588dddaa992a8d728b25bd2f1cdc9897b7be5')
    events=defaultdict(list)
    with ZipFile(path) as z, z.open('IsojunnoMiller_2018_btab.csv') as f:
        book=reader(TextIOWrapper(f))
        assert next(book)[1:4]==['ind','sfromtot','duration']
        for line in book:
            tag=line[1]
            if tag.startswith('sw'):
                t,d=(int(round(Decimal(x)*1000)) for x in line[2:4])
                events[tag].append((t,t+d))
    hist=pin('Manuscript_mtab_etab.Rd','966fe64865e55ed970cfd2e1cc54f271b9daa00dc8ae6b5764fcb9c5e06860bb')
    minutes=rdata.read_rda(hist)['mtab']
    times=defaultdict(dict)
    for tag,second,hits,share in minutes[['Tag_ID','sfromtot','nBUZZ','BUZZ_prop']].dropna().itertuples(index=False,name=None):
        times[str(tag)][round(1000*second)]=Decimal(str(share))*1000*multiplier
    results=defaultdict(list)
    count=0
    for tag,rows in events.items():
        windows=times[tag]
        first=min(windows)
        occupied=defaultdict(set)
        for i,(t,e) in enumerate(rows):
            bin1=(t-first)//60000
            bin2=(e-1-first)//60000
            for k in range(bin1,bin2+1):
                occupied[first+k*60000].add(i)
        for u,sec in windows.items():
            if u+60000 not in windows:continue
            indices=occupied[u]&occupied[u+60000]
            for idx in indices:
                t,e=rows[idx]
                if not (u<=t and e<=u+120000): continue
                count+=1
                if len(occupied[u])!=1 or len(occupied[u+60000])!=1:continue
                after=windows[u+60000]
                inferred_start=u+60000-sec
                errors=(abs(inferred_start-t),abs(sec+after-(e-t)),abs(u+60000-after-t))
                for key in [tag[2:4],'all']:
                    results[key].append([int(x<=Decimal('1000.000001')) for x in errors])
    print('independent incident windows',count)
    for yr,values in sorted(results.items()):
        print(yr,len(values),[sum(col) for col in zip(*values)])

def check_drift():
    path=pin('Supplementary_data.Rdata','aba021b76f73f759ac98bc435e85faaca4320812a3526502917365b6cbdbd7b8')
    m=rdata.read_rda(path)['mtab']
    sets=defaultdict(dict)
    for tag,t,d in m[['ind','datetime','depth_first']].itertuples(index=False,name=None):
        if str(tag)[5:8] in ('248','250'):
            try:
                depth=float(d)
            except (TypeError,ValueError):
                depth=math.nan
            sets[tag][round(t*1000)]=depth
    def interpolate(grid,t,anchor):
        k=anchor+(t-anchor)//60000*60000
        if t==k:
            return grid.get(k,math.nan)
        a,b=grid.get(k,math.nan),grid.get(k+60000,math.nan)
        return a+(b-a)*(t-k)/60000
    for tag in sorted(sets):
        other=tag[:-1]+('a' if tag[-1]=='b' else 'b')
        x,y=sets[tag],sets[other]
        lo=max(min(x),min(y))
        hi=min(max(x),max(y))
        base=min(y)
        n=(hi-lo)//1800000
        thirds=[[],[],[]]
        for i in range(n):
            begin=lo+1800000*i
            tracks={}
            for time in x:
                if begin<=time<begin+1800000:
                    vals=[x[time]-interpolate(y,time+1000*s,base) for s in range(-20,21)]
                    if all(math.isfinite(z) for z in vals):
                        tracks[time]=vals
            active=sum((t+60000 in tracks and abs(x[t+60000]-x[t])>=20) for t in tracks)
            if active<8:continue
            losses={}
            for off,delta in enumerate(zip(*tracks.values()),-20):
                diff=median(delta)
                losses[off]=median(abs(z-diff) for z in delta)
            best=[s for s,d in losses.items() if d<=min(losses.values())+1e-10]
            if max(best)-min(best)<=4:
                thirds[(3*i)//n].append(median(best))
        print(tag,[(len(q),median(q) if q else None) for q in thirds])
if __name__=='__main__':
    check_spill(60)
    check_spill(1)
    check_drift()
