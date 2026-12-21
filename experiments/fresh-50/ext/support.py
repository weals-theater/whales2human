"""Inventory only. Pass the directory containing the four pinned inputs."""
from collections import Counter, defaultdict
from bisect import bisect_right, bisect_left
from hashlib import sha256
import csv
import io
import sys
import zipfile
from pathlib import Path
import numpy as np
import rdata

root=Path(sys.argv[1]).resolve()
def pinned(path, digest):
    file=root/path
    assert sha256(file.read_bytes()).hexdigest()==digest
    return file

archive=pinned("buzz.zip","2b11e1a81e552916a49a3a494ad588dddaa992a8d728b25bd2f1cdc9897b7be5")
old=pinned('Manuscript_mtab_etab.Rd','966fe64865e55ed970cfd2e1cc54f271b9daa00dc8ae6b5764fcb9c5e06860bb')
new=pinned('Supplementary_data.Rdata','aba021b76f73f759ac98bc435e85faaca4320812a3526502917365b6cbdbd7b8')
reader_file=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else Path(__file__).resolve().parents[2]/'gulf_ascent.py'
reader=pinned(reader_file,'37c3e363683d26770b45379d629a6904c5243be05a7e522eaa6de7847beab132')
sys.path.insert(0,str(reader.parent))
from gulf_ascent import gulf

def tables():
    btab=defaultdict(list)
    ltab=defaultdict(list)
    with zipfile.ZipFile(archive) as z:
        for key,dct in (('btab',btab),('ltab',ltab)):
            with z.open('IsojunnoMiller_2018_'+key+'.csv') as raw:
                for r in csv.DictReader(io.TextIOWrapper(raw)):
                    if r['ind'] in ('','NA'): continue
                    t=round(1000*float(r['sfromtot']))
                    w=round(1000*float(r['duration']))
                    if key=='ltab' and w!=500:continue
                    dct[r['ind']].append((t,t+w,r))
    out={}
    for tag,series in btab.items():
        events=sorted(series)
        bins=sorted(ltab[tag],key=lambda row:row[0])
        starts=[x[0] for x in bins]
        out[tag]=[(a,b,r,[x for t,e,x in bins[bisect_left(starts,a):bisect_left(starts,b)] if e<=b]) for a,b,r in events]
    return out
def valid(r,*names):
    return all(r.get(n,'NA') not in ('NA','') and np.isfinite(float(r[n])) for n in names)
def complete(bins, *names):
    return len(bins)>=6 and all(valid(r,*names) for r in bins)
def paired(data):
    # UTC recording origins and physical overlap from T-119 and T-236
    origin = {"sw05_199a":47147-7200,"sw05_199b":52995-7200,"sw05_199c":61032-7200,
          "sw17_182a":61235-282,"sw17_182b":62236,"sw17_186a":61431,"sw17_186b":83333+5}
    spans={"199":(61032-7200,52995-7200+48600),"182":(62236,108052),"186":(83333,128792)}
    for group,(lo,hi) in spans.items():
        tags=[k for k in origin if k[5:8]==group]
        common={tag:[(1000*origin[tag]+a,1000*origin[tag]+b,r,x) for a,b,r,x in data[tag]
                     if 1000*(lo-origin[tag])<=a<1000*(hi-origin[tag])] for tag in tags}
        for B in tags:
            partners=sorted((b,a,r[''],r,x) for tag in tags if tag!=B for a,b,r,x in common[tag])
            for i,(t,*unused) in enumerate(common[B]):
                if i<2 or common[B][i-1][1]>t:continue
                last=bisect_right([p[0] for p in partners],t-30000)-1
                if last<0 or partners[last][0]<t-600000:continue
                if last>0 and partners[last-1][0]==partners[last][0]:continue
                yield group,partners[last],common[B][i-2:i]
def minutes(file,modern=False):
    d=rdata.read_rda(file)
    m=d['mtab']
    if modern:
        tag,time,flag='ind','datetime','BUZZ_pres'
        m['base']=d['fitBool_baseline']
    else:
        tag,time,flag='Tag_ID','Start_UTC','nBUZZ'
        m['base']=m.Session=='Baseline'
    return {str(k):g.sort_values(time)[[time,'depth_first','base',flag]+([] if modern else ['sfromtot','BUZZ_prop'])].to_numpy(float,na_value=np.nan) for k,g in m.groupby(tag,observed=True)}
def inventory():
    counts=defaultdict(lambda:defaultdict(Counter))
    def add(key,group,cat='n'):
        counts[key][group][str(cat)]+=1
    data=tables()
    for k,(_,_,_,a,x),prev in paired(data):
        b=prev[-1][2]
        z=prev[-1][3]
        add('filter-link',k,a['filtBool1'])
        if complete(x,'clickrate'):
            rates=np.array([float(r['clickrate']) for r in x])
            if valid(b,'pitch_var','head_var'):
                add('axis-mix',k,np.mean(rates>=.8*rates.max())>.5)
            if complete(z,'clickrate'):
                add('crest-offset',k,np.argmax(rates)>=len(rates)/2)
            if complete(z,'depth') and valid(b,'depth_mean'):
                add('path-bend',k,np.max(np.abs(np.diff(rates)))>=20)
            if valid(b,'odba_rms','vspeed_mean') and complete(x,'sel'):
                e=np.array([float(r['sel']) for r in x])
                add('swing-cost',k,np.median(e[-3:])>np.median(e[:3]))
        if complete(x,'clickrate','ppeak.max') and complete(z,'clickrate','ppeak.max'):
            def delta(xs):
                rate=np.diff([float(r['clickrate']) for r in xs])
                level=np.diff([float(r['ppeak.max']) for r in xs])
                return level[rate>=4]
            if len(delta(x))>=2 and len(delta(z))>=2:
                add('flatten-db',k,np.median(delta(x)) < -1)
        if valid(a,'vspeed_mean','rMax') and all(valid(r,'vspeed_mean','depth_mean') for _,_,r,_ in prev):
            if float(a['vspeed_mean'])*float(b['vspeed_mean'])<0:
                add('entry-reversal',k,float(a['rMax'])>=62)
    early=minutes(old)
    modern=minutes(new,True)
    for tag,rows in data.items():
        intervals=early[tag]
        windows=np.rint(1000*intervals[:,4]).astype(int)
        for t,e,_,_ in rows:
            j=bisect_right(windows,t)-1
            if j<0 or j+1>=len(windows) or t>=windows[j]+60000:continue
            if windows[j]+60000<e<=windows[j]+120000 and np.isfinite(intervals[j:j+2,3:6]).all():
                add('spill-seconds',tag[2:4],tag)
    for group in ('248','250'):
        a,b=(modern['sw19_'+group+s] for s in 'ab')
        lo,hi=max(a[0,0],b[0,0]),min(a[-1,0],b[-1,0])
        for t in np.arange(lo,hi-1800+1,1800):add('clock-drift',group)
        for i,t in enumerate(a[:,0]):
            j=bisect_right(b[:,0],t)-1
            if i<3 or j<3 or t>=hi or j+1>=len(b):continue
            if np.isfinite(a[i-3:i,3]).all() and np.isfinite(b[j-3:j,3]).all():
                add('tag-error',group,'mixed' if len(set(a[i-3:i,3])|set(b[j-3:j,3]))>1 else 'steady')
    group05=[early['sw05_199'+x] for x in 'abc']
    swss=[np.stack((u.source*60,u.depth,np.ones(len(u.source)),u.buzz),axis=1) for u in gulf(root/'3041.pdf')]
    for k,triad in [('199',group05),('Gulf',swss)]:
        for t in triad[0][:,0]:
            depth,marks=[],[]
            for tag in triad:
                i=bisect_right(tag[:,0],t)-1
                if i<5 or t-tag[i,0]>=60:break
                hist=tag[i-5:i+1,:4]
                if not np.isfinite(hist[:-1]).all() or not np.isfinite(hist[-1,1]) or min(hist[:,2])!=1:break
                depth.append(hist[-1,1])
                marks.append(any(hist[1:4,3]>0))
            if len(depth)<3 or min(depth)<50:continue
            u,m,d=np.argsort(depth)
            if min(depth[d]-depth[m],depth[m]-depth[u])<20:continue
            add('triad-shape',k,'both' if marks[u] and marks[d] else 'one' if marks[u] or marks[d] else 'neither')
            if marks[u]!=marks[d]:
                add('triad-rank',k,marks[u]==(depth[m]-depth[u]<depth[d]-depth[m]))
    for key,groups in counts.items():
        print(key,sum(sum(q.values()) for q in groups.values()),' '.join(f'{k}={dict(z)}' for k,z in groups.items()))

if __name__=='__main__':inventory()
