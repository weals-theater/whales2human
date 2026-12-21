"""Ten-Hz S06 records aligned to the fourth annotated mark from a local other role."""
from collections import Counter
from hashlib import sha256
from math import log, sin, cos
from pathlib import Path
import sys

import numpy as np
from scipy.io import loadmat
from handoff import read, SEC

TAGS = '106a 114a 119a 061b 078a 085a 090a 091a 097a 100a 103a 115b'.split()
END = {'061b': 26830, '078a': 35600, '085a': 34260, '106a': 30655, '119a': 33470}


def fraction(a, b):
    return float(a/b) if b else 0.


def values(z):
    v, p, b, h = np.diff(z[:, ::10], axis=1)
    amp = np.abs([p, b, h])
    ranks = amp.argmax(axis=0)
    abs_v = abs(v)
    below = amp < np.median(amp, axis=1, keepdims=True)
    center = lambda x: fraction(np.arange(1, 7) @ abs(x), abs(x).sum())
    path = lambda x: abs(x) / abs(x).sum() if abs(x).sum() else np.zeros_like(x)
    run = longest = 0
    last = 0
    for step in b:
        run = run+1 if step*last > 0 else int(step != 0)
        longest = max(longest, run)
        last = step
    return [center(h)-center(b), below.all(axis=0).mean(), np.mean(ranks[1:] != ranks[:-1]),
            sum(abs(p[:3]))-sum(abs(p[3:])), fraction(sum(abs_v[2:4]),sum(abs_v)),
            fraction(sum(abs(np.diff(h))),sum(abs(h))),longest,np.mean(v*p > 0),
            sum(abs(path(b)-path(h))),np.median(abs(v-np.median(v))),
            np.mean((abs(p)>np.median(abs(p))) & (abs(b)>np.median(abs(b)))),
            abs(sum(path(h)[:3])-sum(path(h)[3:]))]


def anchors(tags, tag):
    calls = sorted(tags[tag], key=lambda c: (c.start, c.row))
    counts = Counter((x.rec,x.start) for x in calls)
    others = [x for name,lst in tags.items() if name!=tag for x in lst if x.focal and x.gaps]
    own = [r.start for r in calls if r.focal]
    prior = {}
    out = []
    for a in calls:
        if '_' not in a.rec or counts[a.rec,a.start]>1 or len(a.gaps)<3 or min(a.gaps[:3])<SEC//100:
            continue
        q = a.start+sum(a.gaps[:3])
        if a.known:
            if not any(len(x.gaps)==len(a.gaps) and
                       max(abs(u-v) for u,v in zip(x.gaps,a.gaps))<SEC//500 for x in others):
                prior.setdefault(a.rec,[]).append(a)
        elif a.other and not any(a.start-SEC<=s<=q for s in own):
            p = next((p for p in reversed(prior.get(a.rec,[]))
                      if p.start+sum(p.gaps[:3])<a.start and a.start-p.start<=60*SEC),None)
            if p is not None:
                out.append((q,p,a))
    return sorted(out, key=lambda row:(row[0],row[2].row))


def cases(root):
    files = Path(__file__).resolve().parents[2]/'translator/sensors.sha256'
    if not files.exists():
        files = Path(root)/'experiments/translator/sensors.sha256'
    if sha256(files.read_bytes()).hexdigest()!='5c56d07e72de4f82177781ab387220cd3ed0ee7da5e1f939d237383cb278ce35':
        raise ValueError(files)
    pins = {s[5:9]:(s,h) for h,s in map(str.split,files.read_text().splitlines())}
    keys = [l.split('\t')[0] for l in (Path(__file__).resolve().parents[1]/'tracks/ideas.tsv').read_text().splitlines()]
    for day,tags in sorted(read(root).items()):
        for tag in sorted(tags):
            k = tag[2:]
            if k not in TAGS:
                continue
            name, digest = pins[k]
            file = Path(root)/'S06'/name
            if sha256(file.read_bytes()).hexdigest()!=digest:
                raise ValueError(file)
            x = loadmat(file, squeeze_me=True, variable_names=['fs','p','pitch','roll','head'])
            assert x['fs']==10
            dims = [x[i] for i in ('p','pitch','roll','head')]
            n = min(*(len(z) for z in dims), int(10*(END.get(k,1e9)-30)))
            last = -100*SEC
            proposals = anchors(tags,tag)
            kept = 0
            for q,p,a in proposals:
                j = q*10//SEC
                if j<120 or j+61>=n or q-last<61*SEC//10:
                    continue
                raw = np.array([z[j-120:j+62] for z in dims],float)
                if not np.isfinite(raw).all():
                    continue
                # Unwrap forward only, relative to start of baseline for angle levels.
                raw[1:] = np.degrees(np.unwrap(raw[1:],axis=1))
                old, pre, post = raw[:,:61],raw[:,60:121],raw[:,121:]
                old_y, future_y = values(pre), values(post)
                g = a.gaps[:3]
                u,v,w = [log(t/SEC) for t in g]
                valley = (u+w)/2-v
                pa, aa = sum(p.gaps[:3]), sum(g)
                diff = abs(log(aa/pa))
                cues = [w-v, -abs(w-u), (v-u)*(w-v)<0, w-u, -valley, abs(2*valley),
                        min(u,v,w)-max(u,v,w), w-u, diff, valley, u-w, -diff]
                base = [log((a.start-p.start)/SEC),log(pa/SEC),log(aa/SEC)]
                for i,z in enumerate(pre):
                    angle = np.radians(z[-1])
                    level = [sin(angle),cos(angle)] if i==3 else [float(dims[i][j]) if i==0 else np.degrees(dims[i][j])]
                    base.extend(level+[z[-1]-z[0],abs(np.diff(z)).sum()])
                for key,b,c,y in zip(keys,old_y,cues,future_y):
                    yield 'S06',day,key,base+[float(b)],c,y
                last = q
                kept += 1
            print(tag,'anchors',len(proposals),'retained',kept,file=sys.stderr)
