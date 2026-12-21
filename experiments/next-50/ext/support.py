"""Inventory only. Pass the directory containing the three pinned inputs."""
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
    return {str(k):g.sort_values(time)[[time,'depth_first','base',flag]+(['fluken'] if modern else ['sfromtot','BUZZ_prop','RC_prop'])].to_numpy(float,na_value=np.nan) for k,g in m.groupby(tag,observed=True)}
def rates(x, field='clickrate'):
    return np.array([float(r[field]) for r in x])

def split(x):
    cut=len(x)//2
    return x[:cut],x[-cut:]

def inventory():
    counts=defaultdict(lambda:defaultdict(Counter))
    def add(key,group,cat):
        counts[key][group][str(cat)]+=1
    data=tables()
    for k,(_,_,_,a,x),prev in paired(data):
        b=prev[-1][2]
        z=prev[-1][3]
        if complete(x,'clickrate') and complete(z,'clickrate'):
            u,v=split(rates(x))
            if u.sum()+v.sum()>0:
                add('half-load',k,u.sum()>v.sum())
            if complete(z,'depth') and complete(x,'depth'):
                add('pace-lead',k,np.argmax(rates(x))<np.argmax(abs(np.diff(rates(x,'depth')))) + 1)
            r=rates(x)
            add('peak-erosion',k,sum(r==r.max())==1)
            if complete(x,'ppeak.max') and complete(z,'ppeak.max'):
                p=rates(x,'ppeak.max')
                add('rebound-db',k,np.median(p[-2:])-np.median(p[-4:-2])>=1)
        if valid(a,'rMax','repChange','duration') and valid(b,'rMax','repChange','duration'):
            add('peak-density',k,float(a['repChange'])/float(a['duration'])>.2)
    m=minutes(new,True)
    for pair in ('248','250'):
        a,b=(m['sw19_'+pair+q] for q in 'ab')
        lo,hi=max(a[0,0],b[0,0]),min(a[-1,0],b[-1,0])+60
        for t in np.arange(lo,hi-600+1,600):
            add('stroke-pool',pair,'blocks')
        for t in np.arange(lo+60,hi-1800+1,1800):
            add('pressure-sum',pair,'blocks')
    for pair in ('241a 241b','244a 245a','255b 255c','259a 259b'):
        group=pair[:3]
        for first,second in [pair.split(),pair.split()[::-1]]:
            a,b=m['sw19_'+first],m['sw19_'+second]
            for i in range(5,len(b)):
                t=b[i,0]
                j=bisect_right(a[:,0],t)-1
                if j<5 or t-a[j,0]>=60:continue
                x,y=a[j-5:j+1],b[i-5:i+1]
                if not all((np.isfinite(z[:-1]).all() and np.isfinite(z[-1,1]) and np.all(z[:,2]==1)) for z in [x,y]):continue
                if min(x[-1,1],y[-1,1])<100:continue
                marked=x[-3,3]>0
                delta=x[-1,1]-y[-1,1]
                if 20<=abs(delta)<=200:
                    add('depth-swap',group,marked)
                if y[-2,4]>0 and (y[-1,1]-y[-2,1])*(y[-2,1]-y[-3,1])>0:
                    add('stroke-yield',group,marked)
                if np.any(y[-5:-1,3]>0):
                    add('last-layer',group,marked)
                if y[-2,4]!=y[-3,4]:
                    add('stroke-link',group,marked)
    h=minutes(old)
    for tag,rows in data.items():
        v=h[tag]
        past=v[(v[:,3]==1)&(v[:,5]>0)&(v[:,6]>0)]
        for _ in past:add('split-budget',tag[2:4],'single mixed minutes')
    for key,groups in counts.items():
        print(key,sum(sum(q.values()) for q in groups.values()),' '.join(f'{k}={dict(z)}' for k,z in groups.items()))
if __name__=='__main__':inventory()
