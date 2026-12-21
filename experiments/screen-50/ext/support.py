"""Pre-decision coverage only. Run from work as new-days/env/bin/python -IB screen-50/ext/support.py ."""
from collections import Counter, defaultdict
from bisect import bisect_right
from hashlib import sha256
import sys
from pathlib import Path
import numpy as np
import rdata

root = Path(sys.argv[1]).resolve()
reader = root/'upstream/experiments'
assert sha256((reader/'gulf_ascent.py').read_bytes()).hexdigest() == '37c3e363683d26770b45379d629a6904c5243be05a7e522eaa6de7847beab132'
sys.path.insert(0, str(reader))
from gulf_ascent import gulf

pairs19 = ['241a 241b', '244a 245a', '255b 255c', '259a 259b']
groups = ['199a 199b 199c', '182a 182b', '186a 186b']
def load(y):
    rel, pin = (('S160W/Supplementary_data.Rdata','aba021b76f73f759ac98bc435e85faaca4320812a3526502917365b6cbdbd7b8') if y else
                ('S148M/Manuscript_mtab_etab.Rd','966fe64865e55ed970cfd2e1cc54f271b9daa00dc8ae6b5764fcb9c5e06860bb'))
    p = root/'new-days/data'/rel
    assert sha256(p.read_bytes()).hexdigest()==pin
    data = rdata.read_rda(p)
    m = data['mtab']
    tag, time, hit, stroke = ('ind','datetime','BUZZ_pres','fluken') if y else ('Tag_ID','Start_UTC','nBUZZ','fl_rate')
    m['baseline'] = data['fitBool_baseline'] if y else m.Session == 'Baseline'
    cols = [time, 'depth_first', 'baseline', hit, stroke] + ([] if y else ['RC_prop','BUZZ_prop','pitch_mean'])
    out = {}
    for name, part in m.groupby(tag,observed=True):
        grid = part.sort_values(time)[cols].to_numpy(float,na_value=np.nan)
        grid[:,0] = np.rint(grid[:,0]*10)
        assert np.all(np.diff(grid[:,0]) == 600)
        out[name[-4:]] = grid
    return out

old = load(False)
nw = load(True)
stats = defaultdict(lambda:defaultdict(Counter))
def add(key, group, condition):
    stats[key][group][str(condition)] += 1

for pair in ['248','250']:
    a,b = (nw[pair+x] for x in 'ab')
    first = max(a[0,0], b[0,0])
    end = min(a[-1,0], b[-1,0])+600
    for key, col in [('stroke-retain',4),('buzz-cap',3)]:
        for s in [a,b]:
            take = s[(s[:,0]>=first) & (s[:,0]+600<=end)]
            add(key,pair,f'bins={len(take)}, finite={int(np.isfinite(take[:,col]).sum())}')
    # Independent non-overlapping depth contexts. Reserve ±10 bins for offset search.
    for t in np.arange(first+10*600, end-(30+10)*600+1,30*600):
        add('clock-race',pair,'blocks')

# All pair features use complete past observations only, never preserving future coverage.
for group in groups+pairs19:
    table = nw if group in pairs19 else old
    for b in group.split():
        B = table[b]
        for a in group.split():
            if b==a:continue
            A = table[a]
            for i in range(5,len(B)):
                t = B[i,0]
                j = bisect_right(A[:,0],t)-1
                if j<5 or t-A[j,0]>=600:continue
                if not (np.all(B[i-5:i+1,2]==1) and np.all(A[j-5:j+1,2]==1)):continue
                if not np.isfinite([A[j,1], B[i,1]]).all() or min(A[j,1],B[i,1]) < 100: continue
                U, V = A[j-5:j], B[i-5:i]
                if not np.isfinite(U).all() or not np.isfinite(V).all():continue
                mark = U[-2,3]>0
                k = group.split()[0][:3]
                if table is old:
                    n = sum(U[-3:-1,3])
                    add('buzz-surplus', k, min(2, int(n)))
                    active = U[-2,5]+U[-2,6]
                    if active>0:
                        add('minute-budget',k,U[-2,6]>=.2*active)
                    if abs(V[-1,7])>abs(V[-2,7]):
                        add('pitch-curl',k,mark)
                else:
                    cue = U[:4,3]
                    if sum(cue)==2:
                        add('cluster-bins',k, int(np.diff(np.flatnonzero(cue))[0]))
                    if abs(B[i,1]-V[-1,1])>=10:
                        add('excursion-side',k, 'none' if not mark else 'aligned' if (A[j,1]-B[i,1])*(B[i,1]-V[-1,1])>0 else 'opposed')
                    # all 5 previously visited layers must be known
                    if len(set(np.floor(V[:,1]/25)))>=2:
                        add('return-band',k,mark)
                    # B moved in same direction for two minutes; A cue read from its penultimate bin.
                    if (B[i,1]-V[-1,1])*(V[-1,1]-V[-2,1])>0:
                        add('buzz-minimum',k,mark)

tags=gulf(root/'new-days/trio/3041.pdf')
swss=[np.stack((u.source*600,u.depth,np.ones(len(u.source)),u.buzz),axis=1) for u in tags]
for k, triad in [('199',[old[z] for z in groups[0].split()]),('Gulf',swss)]:
    for t in triad[0][:,0]:
        now, before, valid = [], [], True
        for dev in triad:
            j = bisect_right(dev[:,0],t)-1
            if j<5 or t-dev[j,0]>=600 or not np.all(dev[j-5:j+1,2]==1):
                valid=False
                break
            h=dev[j-5:j+1]
            if not np.isfinite(h[:,1]).all() or not np.isfinite(h[:-1,3]).all():
                valid=False
                break
            now.append(h[-1,1])
            before.append(any(h[1:4,3]>0))
        if not valid or min(now)<50:continue
        x,y,z=np.argsort(now)
        if min(now[y]-now[x],now[z]-now[y])<20:continue
        add('joint-drift',k,before[y])
        if k=='Gulf' and before[x]!=before[z]:
            add('plot-prefix',k,'above' if before[x] else 'below')

for key, ds in stats.items():
    print(key,sum(sum(c.values()) for c in ds.values()),'|', ' '.join(f'{k}={dict(v)}' for k,v in ds.items()))
