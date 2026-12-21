"""Frequency redistribution and the next series. Selection from T-910 and T-922."""
from collections import Counter, defaultdict
import csv
from datetime import date
from hashlib import sha256
from math import log
from pathlib import Path
import sys

import numpy as np

SEC = 10_000_000
PINS = {
    "S19A/retag.csv": "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856",
    "S58B/codasp.csv": "770af6f8057d6b88ccbf18b815015955795cbd7b20ae65733153d28cf117cb5b",
    "S58B/codamd.csv": "e3fc6b402eeafa94a168ed215255255ed3d3acbeef2d65abe54312526b42a899",
    "S182C/clickspec.csv": "f9a0c5589022eb77c8947ed0b7db4c271ab4d8caa739cacf15fd7b6517ab1c60"}


def read(root, name):
    path = root/name
    if sha256(path.read_bytes()).hexdigest() != PINS[name]:
        raise ValueError(name)
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def spectra(root):
    raw = defaultdict(list)
    for r in read(root, "S182C/clickspec.csv"):
        if not raw:
            keys = [k for k in list(r)[2:] if 2000 <= float(k) < 10000]
            f = np.array(keys, float)/1000
            assert len(f) == 34 and (np.diff(f) > 0).all()
        raw[r["codanum"]].append((int(r["clicknum"]), [float(r[k]) for k in keys]))
    valid = {}
    for key, items in raw.items():
        if sorted(i for i,v in items) != [1,2,3,4,5]:
            continue
        v = np.array([x for _,x in sorted(items)])
        if np.isfinite(v).all() and v.min() >= 0 and (v.sum(1) > 0).all():
            valid[key] = v
    return f, valid


def structure(f, v):
    total = v.sum(1)
    density = v/total[:,None]
    cdf = density.cumsum(1)
    width = f[(cdf >= .9).argmax(1)] - f[(cdf >= .1).argmax(1)]
    controls = [np.abs(np.diff(density, axis=0)).sum(1).mean()/2,
                (density@f).mean(), width.mean(), np.log(total).mean(), np.ptp(np.log(total))]
    return density, controls


def sessions(root):
    auto = {r["codanum"]:r for r in read(root, "S58B/codasp.csv")}
    hand = {r["codanum"]:r for r in read(root, "S58B/codamd.csv")}
    records, claims = defaultdict(list), defaultdict(list)
    for i, r in enumerate(read(root, "S19A/retag.csv"), 2):
        d,m,y = r["Date"].replace("מרץ","03").replace("מאי","05").split("-")
        day = date(int(y),int(m),int(d)).isoformat()
        r["id"], r["row"] = int(r["IDN"]), i
        r["start"] = round(float(r["TsTo"])*SEC)
        n = int(r["nClicks"])
        g = [round(float(r.get(f"ICI{j}") or 0)*SEC) for j in range(1,n)]
        r["g"] = g if 3 <= n <= 41 and min(g) > 0 else []
        r["end"] = r["start"] + sum(g)
        focal = r["Whale"] == "1" and r["Focal"] == "1.0" and r["id"] > 0
        r["own"] = focal and r["id"] != 9999
        r["other"] = r["Whale"] == "2" and r["Focal"] == "0.0" and r["id"] == 0
        if focal and r["g"]:
            claims[day,len(g)].append(r)
        if "_" in r["REC"]:
            records[day,r["Tag"],r["REC"]].append(r)
        key = r["codaNUM2018"]
        r["code"] = None
        if key in auto and key in hand:
            s = auto[key]["autovpkcodastr"]
            if (len(s) == 5 and set(s) <= set("ai")
                    and all(t["focal"] == "True" and t["whale"].strip().casefold()
                            == r["Name"].strip().casefold() for t in (auto[key],hand[key]))
                    and abs(round(float(hand[key]["Duration"])*SEC)-sum(g)) <= 10000):
                r["code"] = s,hand[key]["handv"]
    for (day,tag,rec),seq in sorted(records.items()):
        counts = Counter(r["start"] for r in seq)
        for r in seq:
            r["usable"] = bool(r["g"]) and counts[r["start"]] == 1
            r["dist"] = min((max(abs(x-y) for x,y in zip(r["g"],q["g"]))
                             for q in claims[day,len(r["g"])] if q["Tag"] != tag), default=SEC)
        yield day,tag,sorted(seq, key=lambda r:(r["start"],r["row"]))


def triples(root):
    for day,tag,seq in sessions(root):
        for j,(a,b) in enumerate(zip(seq,seq[1:])):
            if not (a["usable"] and a["own"] and len(a["g"])==4 and a["code"]
                    and a["dist"] > SEC//500 and b["usable"] and b["other"]
                    and SEC//20 <= b["start"]-a["end"] <= 10*SEC):
                continue
            prior = [r for r in seq[:j] if r["other"] and r["usable"]
                     and SEC//20 <= a["start"]-r["end"] <= 60*SEC]
            if not prior:
                continue
            activity = sum(r["other"] and 0<a["start"]-r["start"]<=60*SEC for r in seq[:j])
            yield day,tag,max(prior,key=lambda r:r["end"]),a,b,activity


def history(p,a,activity):
    s,manual = a["code"]
    z,g = [[u/SEC for u in c["g"]] for c in (p,a)]
    return [log(z[0]),log(z[1]),log(z[-1]),log(len(z)+1),log(sum(z)),
            abs(log(z[1]/z[0])),log((a["start"]-p["end"])/SEC),
            *map(log,g),log(sum(g)),s.count("a"),s.count("a") >= 3,
            manual == "a",manual == "i",log(max(z)/min(z)),z[0]/sum(z[:2]),
            len(z) == 2,log(1+activity),abs(log(sum(z)/sum(g)))]


def quarter(g):
    # Split each gap into four equal pieces, then regroup by index.
    n = len(g)
    shares = np.repeat(np.asarray(g,dtype=np.int64),4).reshape(4,n).sum(1)/(4*sum(g))
    cumulative = np.cumsum([0]+list(g))/sum(g)
    check = np.diff(np.interp(np.arange(5)/4,np.arange(n+1)/n,cumulative))
    np.testing.assert_allclose(check,shares,rtol=0,atol=1e-12)
    return shares


def contrasts(p,a,b,activity,f,v):
    X = history(p,a,activity)
    p,a,b = (quarter(r["g"]) for r in (p,a,b))
    D, ctrl = structure(f,v)
    def entropy(q):
        return -q[q>0]@np.log(q[q>0])
    E = np.abs(np.diff([entropy(u) for u in D]))
    W = np.abs(np.diff(D.cumsum(1),axis=0)).sum(1)*np.diff(f)[0]
    C = np.diff(D@f)
    R = np.maximum(0,W-np.abs(C))
    X += [*p,*a,*ctrl,W.sum(),R.sum(),E.sum()]
    w,r,e = (u/u.sum() if u.sum()>0 else np.full(4,.25) for u in (W,R,E))

    def center(q):
        return q@np.arange(1,5)
    def inside(q):
        return q[1]+q[2]
    def even(q):
        return q[1]+q[3]
    def edge(q):
        return q[3]-q[0]
    def jump(q):
        return abs(np.diff(q)).max()
    def agreement(q):
        return -abs(np.cumsum(q-p)[:3]).sum()
    def half(q):
        i = np.searchsorted(q.cumsum(),.5)
        return (i+(.5-q[:i].sum())/q[i])/4
    def asym(q):
        return abs(q[0]-q[3])+abs(q[1]-q[2])
    def adjacent(q):
        i,j = np.argsort(-q,kind="stable")[:2]
        return bool(abs(i-j)==1)
    pairs=[
        (center(w)-center(a),center(b)-center(p)),
        (inside(w)-inside(a),inside(b)-inside(p)),
        (even(w)-even(a),even(b)-even(p)),
        (entropy(a)-entropy(w),entropy(p)-entropy(b)),
        (np.argmin(w)-np.argmin(a),np.argmin(b)-np.argmin(p)),
        (edge(r),edge(b)-edge(p)),
        (jump(r),jump(b)-jump(p)),
        (agreement(r),agreement(b)),
        (half(e)-half(a),half(b)-half(p)),
        (-asym(e),asym(p)-asym(b)),
        (adjacent(e),adjacent(b)),
        (C[:2].sum()*C[2:].sum()<0,bool((p[:2].sum()-.5)*(b[:2].sum()-.5)<0)),
        (C[2]-C[1],(b[2]-b[1])-(p[2]-p[1]))]
    return X,pairs


def fit(x,y,tr,te):
    mu = x[tr].mean(axis=0)
    sd = x[tr].std(axis=0)
    sd[sd<1e-12] = 1
    z = (x-mu)/sd
    m = y[tr].mean()
    w = np.linalg.solve(z[tr].T@z[tr]+10*np.eye(len(mu)),z[tr].T@(y[tr]-m))
    pred = m+z[te]@w
    raw = np.column_stack((np.ones(len(x)),x))
    pen = np.diag(np.r_[0,np.sqrt(10)*sd])
    coef = np.linalg.lstsq(np.vstack((raw[tr],pen)),np.r_[y[tr],np.zeros(len(pen))],rcond=None)[0]
    np.testing.assert_allclose(raw[te]@coef,pred,atol=1e-8)
    return pred,w[-1],z[te,-1]


def assess(key,rows):
    counts = Counter(r[0] for r in rows)
    kept = [r for r in rows if counts[r[0]]>=2]
    if not kept:
        return "Нет дат с двумя примерами.","открыта","Недостаточно данных."
    d,x,c,y,ids = zip(*kept)
    binary = isinstance(y[0],bool)
    assert all(isinstance(v,bool)==binary for v in y)
    d,x,c,y = np.array(d),np.asarray(x,float),np.asarray(c,float),np.asarray(y,float)
    results = []
    misses = []
    varying = 0
    for day in sorted(set(d)):
        test = d==day
        tr = ~test
        varying += int(np.ptp(c[test])>0)
        base = fit(x,y,tr,test)[0]
        add,beta,standard = fit(np.c_[x,c],y,tr,test)
        alt = add + beta*(np.roll(standard,len(standard)//2)-standard)
        constant = y[tr].mean() if binary else np.median(y[tr])
        def loss(q):
            return np.mean((np.clip(q,0,1)-y[test])**2 if binary else abs(q-y[test]))
        def errors(q):
            return (np.clip(q,0,1)-y[test])**2 if binary else abs(q-y[test])
        for j,dx,dy in zip(np.flatnonzero(test),errors(base),errors(add)):
            misses.append((dy-dx,day,ids[j],dx,dy))
        scores = [loss(q) for q in (base,add,alt,constant)]+[beta]
        print(key,day,sum(test),*scores,file=sys.stderr)
        results.append(scores)
    print("miss",key,*max(misses),file=sys.stderr)
    table = np.array(results)
    a,b,rot,fixed,slope = table.mean(axis=0)
    gain = table[:,0]-table[:,1]
    minimum = (gain.sum()-gain.max())/(len(gain)-1) if len(gain)>1 else 0.
    nonmodal = len(c)-max(Counter(c).values())
    enough = (len(d)>=30 and varying>=5 and nonmodal>=8
              and (not binary or min(y.sum(),len(y)-y.sum())>=8))
    status = "открыта"
    if enough:
        if b>=a or slope<=0:
            status = "отклонена"
        elif b<=.99*a and b<min(rot,fixed) and minimum>0:
            status = "кандидат"
    metric = "Брайер" if binary else "MAE"
    report = (f"n={len(d)}, дат {len(gain)}. {metric} {a:.7f} → {b:.7f}, "
              f"сдвиг {rot:.7f}, константа {fixed:.7f}.")
    caveat = (f"Дат с изменением признака {varying}, немодальных значений {nonmodal}. "
              f"Дат с выигрышем {sum(gain>0)}, "
              f"наклон {slope:+.6f}, минимум без даты {minimum:+.7f}.")
    if binary:
        caveat += f" Событий {int(y.sum())}."
    if not enough:
        caveat += " Мало данных по правилам отбора."
    return report,status,caveat


def main(root):
    keys = [s.split("\t")[0] for s in Path(__file__).with_name("ideas.tsv").read_text().splitlines()]
    assert len(keys)==len(set(keys))==13
    data = defaultdict(list)
    cases=sorted(triples(root),key=lambda r:(r[0],r[1],r[3]["start"],r[3]["row"]))
    print("eligible",len(cases),"distinct P/A/B rows",
          len({r["row"] for item in cases for r in item[2:5]}),file=sys.stderr)
    f,table=spectra(root)
    for d,tag,p,a,b,activity in cases:
        code=a["codaNUM2018"]
        if code not in table:
            continue
        base,trials = contrasts(p,a,b,activity,f,table[code])
        for k,(cue,target) in zip(keys,trials,strict=True):
            if target is not None:
                data[k].append((d,base,cue,target,(p["row"],a["row"],b["row"])))
    print("with spectra",len(data[keys[0]]),"before date rule",file=sys.stderr)
    for col,label in ((2,"cue"),(3,"outcome")):
        arr=np.array([[row[col] for row in data[k]] for k in keys],float)
        similarity=abs(np.corrcoef(arr)-np.identity(len(keys)))
        i,j=np.unravel_index(similarity.argmax(),similarity.shape)
        print("largest absolute correlation",label,keys[i],keys[j],similarity[i,j],file=sys.stderr)
    for k in keys:
        print(k,*assess(k,data[k]),sep="\t")


if __name__=="__main__":
    main(Path(sys.argv[1]))
