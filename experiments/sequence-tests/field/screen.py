"""Five Mediterranean archive checks and ten paired Norway forecasts."""
from bisect import bisect_left
from collections import defaultdict
import csv
from hashlib import sha256
import io
from itertools import combinations, groupby, pairwise
from math import log
from pathlib import Path
from statistics import fmean, median
import sys
from zipfile import ZipFile

import numpy as np

MED_SHA = "67148f6eed6d8373755eabe9409941e4fc033d34c365949d3a77897f5ebe2d71"
BUZZ_SHA = "2b11e1a81e552916a49a3a494ad588dddaa992a8d728b25bd2f1cdc9897b7be5"
QUESTIONS = [x.split("\t")[0] for x in Path(__file__).with_name("ideas.tsv").read_text().splitlines()]


def group(seq, key):
    out = defaultdict(list)
    for r in seq:
        out[key(r)].append(r)
    return out


def mean(rows):
    return tuple(map(fmean, zip(*rows)))


def med_data(path):
    if sha256(path.read_bytes()).hexdigest() != MED_SHA:
        raise ValueError("Check S782M data")
    with path.open() as f:
        for r in csv.DictReader(f):
            if r["nclicks"] != "4":
                continue
            gaps = tuple(float(r[f"ICI{i}"]) for i in (1,2,3))
            if min(gaps) > 0:
                yield ((int(r["year"]),r["loc"],r["date"],r["file"]),
                       int(r["codatype"]),r["codacontam"]=="clean",gaps)


def med_scores(rows):
    cells = group(rows,lambda r:(r[0],r[1]))
    for (file,t),series in cells.items():
        if len(series) < 2:
            continue
        g = np.array([r[-1] for r in series])
        i,j = np.triu_indices(len(g),1)
        diff = abs(np.log(g[i])-np.log(g[j]))
        yield 0,file,diff[:,2].mean(),diff[:,:2].mean()
        diff = abs(g[i].cumsum(axis=1)-g[j].cumsum(axis=1))
        yield 1,file,diff[:,[0,2]].mean(),diff[:,1].mean()

    for (year,area),test in group(rows,lambda r:r[0][:2]).items():
        others = [r for r in rows if r[0][0]!=year and r[0][1]!=area]
        for k in range(2,5):
            train = [r for r in others if (k!=2 or r[-1][0]!=r[-1][1]) and (k!=3 or r[2])]
            pool = {t:v for t,v in group(train,lambda r:r[1]).items() if len(v)>=5}
            if len(pool)<2:
                continue
            if k==2:
                def vote(seq):
                    return np.sign(sum(np.sign(g[1]-g[0]) for *_,g in seq))
                prior = vote(train)
                votes = {t:vote(v) for t,v in pool.items()}
            else:
                centers, alt = {}, {}
                for t,records in pool.items():
                    g = np.log([r[-1] for r in records])
                    centers[t] = np.median(g,axis=0)
                    if k==3:
                        alt[t] = np.quantile(g,[.1,.9],axis=0)
                    else:
                        local = group(records,lambda r:r[0])
                        subset = [np.median(np.log([r[-1] for r in v]),axis=0)
                                  for v in local.values()]
                        alt[t] = np.median(subset,axis=0)
            for file,t,clean,g in test:
                if t not in pool:
                    continue
                if k==2:
                    direction = np.sign(g[1]-g[0])
                    if direction:
                        yield k,file,(1+direction*votes[t])/2,(1+direction*prior)/2
                else:
                    x = np.log(g)
                    def predict(lib,box=False):
                        return min((np.linalg.norm(x-(np.clip(x,*z) if box else z)), label)
                                   for label,z in lib.items())[1]
                    yield k,file,predict(alt,k==3)==t,predict(centers)==t


def med_summary(cases):
    for k,rows in sorted(group(cases,lambda r:r[0]).items()):
        scores = [(file,(a,b)) for i,file,a,b in rows]
        for length in (4,3):
            scores = [(key,mean([p for _,p in v]))
                      for key,v in group(scores,lambda p:p[0][:length]).items()]
        by_year = [mean([p for _,p in v]) for v in group(scores,lambda p:p[0][0]).values()]
        by_area = []
        for area,sub in sorted(group(scores,lambda p:p[0][1]).items()):
            d = [fmean(a-b for _,(a,b) in v) for v in group(sub,lambda p:p[0][0]).values()]
            by_area.append(fmean(d))
        a,b = mean(by_year)
        deltas = [x-y for x,y in by_year]
        wins = sum(x>1e-12 for x in deltas)
        worst = (sum(deltas)-max(deltas))/(len(deltas)-1)
        verdict = "открыта"
        if len(rows)>=20 and len(by_year)>=5 and len(by_area)==2:
            if a-b <= 1e-12:
                verdict = "отклонена"
            elif min(by_area)>0 and worst>0 and 3*wins>=2*len(deltas):
                verdict = "кандидат"
        print(QUESTIONS[k],f"{len(rows)} сравнений, {len(by_year)} лет. A {a:.7f}, B {b:.7f}.",
              verdict,f"Разность BAL {by_area[0]:+.6f}, HEL {by_area[1]:+.6f}. Положительных лет {wins}. Минимум без года {worst:+.7f}.",sep="\t")


START = {"sw05_199a":39947, "sw05_199b":45795, "sw05_199c":53832,
         "sw17_182a":60953, "sw17_182b":62236, "sw17_186a":61431, "sw17_186b":83338}
SPAN = {"199":(53832,94395), "182":(62236,108052), "186":(83333,128792)}


def stamps(z, name):
    with z.open(f"IsojunnoMiller_2018_{name}.csv") as raw:
        for r in csv.DictReader(io.TextIOWrapper(raw)):
            tag = r["ind"]
            if tag not in START:
                continue
            t = round(1000*float(r["sfromtot"])) + START[tag]*1000
            yield tag,t,t+round(1000*float(r["duration"])),r


def buzz_data(path):
    if sha256(path.read_bytes()).hexdigest() != BUZZ_SHA:
        raise ValueError("Check S101B data")
    with ZipFile(path) as z:
        bins = defaultdict(list)
        for tag,a,b,r in stamps(z,"ltab"):
            if b-a == 500:
                bins[tag].append((a,r))
        for rows in bins.values():
            rows.sort(key=lambda p:p[0])
        index = {tag:[t for t,r in rows] for tag,rows in bins.items()}
        events = defaultdict(list)
        for tag,a,b,r in stamps(z,"btab"):
            lo,hi = SPAN[tag[5:8]]
            if not lo*1000 <= a < hi*1000:
                continue
            times = index[tag]
            inside = bins[tag][bisect_left(times,a):bisect_left(times,b-499)]
            valid = len(inside)>=6 and all(q[0]-p[0]==500 for p,q in pairwise(inside))
            features = measure(inside) if valid else {}
            depth = float(r["depth_mean"]) if r["depth_mean"] not in ("","NA") else np.nan
            events[tag].append((a,b,features,(log((b-a)/1000),depth,features.get("max",np.nan))))
    for seq in events.values():
        seq.sort(key=lambda r:r[0])
    return events


def measure(series):
    def column(k):
        return np.array([float(r[k]) if r[k] not in ("NA","") else np.nan for t,r in series])
    v,p,d,s = map(column,["clickrate","ppeak.max","depth","sel"])
    if not np.isfinite(v).all() or v.sum()<=0:
        return {}
    n = len(v)
    t = np.linspace(0,1,n)
    w = v/v.sum()
    out = {"max":max(v),5:np.mean(np.diff(v)==0)}
    top = v>=.8*max(v)
    longest = max(len(list(g)) for b,g in groupby(top) if b)
    out[6] = 1-longest/top.sum()
    if np.isfinite(d).all():
        out[7] = np.mean(np.sign(np.diff(v))*np.sign(np.diff(d)))
    if np.isfinite(p).all():
        if np.ptp(v)>0 and np.ptp(p)>0:
            out[1] = (v@np.roll(p,-1)-p@np.roll(v,-1))/(2*np.ptp(v)*np.ptp(p))
        diff = [abs(p[i]-p[j]) for i,j in combinations(range(n),2) if j>i+1 and v[i]==v[j]]
        if diff:
            out[9] = fmean(diff)
    if np.isfinite(s).all():
        z = 10**((s-s.max())/10)
        z /= z.sum()
        out[0],out[2],out[8] = n*(z@z),(z-w)@t,z@abs(t-.5)
        if np.isfinite(d).all():
            out[3] = (z-w)@d
        if np.isfinite(p).all():
            slope = (s-p)-10*np.log10(np.where(v>0,v/2,1))
            use = np.diff(slope)[(v[:-1]>0)&(np.diff(v)>0)]
            if len(use):
                out[4] = median(use)
    return out


def matches(events):
    for tag,seq in sorted(events.items()):
        key = tag[5:8]
        partners = sorted([row for t,x in events.items() if t!=tag and t[5:8]==key for row in x],
                          key=lambda row:row[1])
        for i in range(2,len(seq)):
            earlier,prev,target = seq[i-2:i+1]
            now = target[0]
            if max(earlier[1],prev[1])>now:
                continue
            past = [r for r in partners if 30000<=now-r[1]<=600000]
            if not past or len(past)>1 and past[-1][1]==past[-2][1]:
                continue
            donor = past[-1]
            for j in range(10):
                if any(j not in a[2] for a in (donor,earlier,prev,target)):
                    continue
                row = [target[2][j],donor[2][j],prev[2][j],earlier[2][j],
                       *prev[3],*earlier[3],log(1+(now-prev[1])/1000),
                       *donor[3],log((now-donor[1])/1000)]
                if np.isfinite(row).all():
                    yield j,key,tag,row


def fit(train,test,use):
    sel = slice(1 if use else 2,None)
    x,y = train[:,sel],train[:,0]
    mu, sd = x.mean(axis=0),x.std(axis=0)
    sd[sd==0]=1
    u = (x-mu)/sd
    coef = np.linalg.solve(u.T@u+10*np.eye(u.shape[1]),u.T@(y-y.mean()))
    other = np.linalg.lstsq(np.vstack([u,np.eye(u.shape[1])*np.sqrt(10)]),
                            np.r_[y-y.mean(),np.zeros(len(coef))],rcond=None)[0]
    np.testing.assert_allclose(coef,other,atol=1e-9)
    return y.mean()+((test[:,sel]-mu)/sd)@coef, coef[0]


def buzz_summary(cases):
    groups = group(cases,lambda q:q[0])
    for j in range(10):
        sets = group(groups[j],lambda q:q[1])
        train = np.asarray([row for _,_,_,row in sets["199"]])
        lost, notes, gains, keep, n = [],[],[],[],[]
        for day in ("182","186"):
            by_tag = group(sets[day],lambda q:q[2])
            panel = []
            for tag,h in sorted(by_tag.items()):
                if len(h)<2 or len(train)<2:
                    continue
                test = np.asarray([r[-1] for r in h])
                real,beta = fit(train,test,True)
                base,_ = fit(train,test,False)
                shifted = test.copy()
                shifted[:,1] = np.roll(test[:,1],-(len(h)//2))
                fake,_ = fit(train,shifted,True)
                err = abs(np.column_stack([base,real,fake,test[:,2]])-test[:,0,None])
                panel.append(err)
                gains.append(np.mean(err[:,0]-err[:,1]))
            n.append(sum(map(len,panel)))
            if not panel:
                lost.append(day+" без оценки")
                continue
            a,b,c,d = np.vstack(panel).mean(axis=0)
            lost.append(f"{day} {a:.6g}→{b:.6g}")
            notes.append(f"{c:.6g}/{d:.6g}")
            keep.append((a>b and a>0 and (a-b)/a>=.01 and b<min(c,d)))
            if b>=a:
                gains.append(-np.inf)
        verdict = "открыта"
        if len(train)>=40 and min(n)>=20:
            if beta<=0 or -np.inf in gains:
                verdict = "отклонена"
            elif all(keep) and len(gains)==4 and min(gains)>0:
                verdict = "кандидат"
        details = f"Наклон {beta:+.6g}. Сдвиг/повтор " + ", ".join(notes) if notes else "Недостаточно полных рядов"
        print(QUESTIONS[5+j],f"N {len(train)}/{n[0]}/{n[1]}. MAE "+", ".join(lost)+".",verdict,details,sep="\t")


if __name__=="__main__":
    folder = Path(sys.argv[1])
    med_summary(med_scores(list(med_data(folder/"data_MedSpermWhales_AnalysedCodas.csv"))))
    buzz_summary(matches(buzz_data(folder/"buzz.zip")))
