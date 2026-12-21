"""S03. Conditional on 5 clicks. Separate leave-date-out fit for each test."""
from collections import Counter
import csv
from hashlib import sha256
from math import log
from pathlib import Path
from statistics import median
import sys

import numpy as np


def read(path):
    if sha256(path.read_bytes()).hexdigest() != "7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d":
        raise ValueError("Check S03 version")
    rows = []
    for row in csv.DictReader(path.open()):
        letters = row["autovpkcodastr"]
        gaps = [float(row[f"ICI{i}"]) for i in range(1,26) if row[f"ICI{i}"]]
        if len(letters)<5 or set(letters)-set("ai") or len(letters)!=1+len(gaps):
            continue
        if min(gaps)<=0 or not np.isfinite(gaps).all():
            continue
        a,b,c,d = gaps[:4]
        p,q,r,s,t = [int(l=="a") for l in letters[:5]]
        h = [p,q,r,s]
        changes = [p!=q,q!=r,r!=s]
        rhythm = h+[log(a),log(b),log(c),log(a+b+c)]
        history = h+changes+[sum(changes)]
        cues = [p==s!=q==r,p==q!=r==s,p!=q==r==s,p==q==r!=s,p==r!=q==s,q==r==s,
                a/(a+b+c),log(min(a,c)/b),-abs(log(b*b/a/c)),log(c/a)]
        targets = [d>1.5*max(a,b,c),(d-c)*(c-b)<0,-abs(log(d/a)),abs(log(d/median((a,b,c)))),
                   abs(log(d/c))-abs(log(d/b)),min(a,b,c)<=d<=max(a,b,c),t,t!=s,t==r,t==q]
        rows.append((row["date"],rhythm,history,cues,targets))
    counts = Counter(r[0] for r in rows)
    return [r for r in rows if counts[r[0]]>1]


def model(x,y,train,test):
    mu, sd = x[train].mean(axis=0), x[train].std(axis=0)
    sd[sd<1e-12] = 1
    z = (x-mu)/sd
    a = z[train]
    b = y[train]-y[train].mean()
    penalty = np.eye(x.shape[1])*10
    weights = np.linalg.solve(a.T@a+penalty,a.T@b)
    audit = np.linalg.lstsq(np.vstack([a,np.sqrt(penalty)]),
                            np.r_[b,np.zeros(len(weights))],rcond=None)[0]
    np.testing.assert_allclose(weights,audit,rtol=1e-9,atol=1e-10)
    values = z[test].copy()
    res = y[train].mean()+values@weights
    values[:,-1] = np.roll(values[:,-1],-(len(values)//2))
    return res,y[train].mean()+values@weights,weights[-1]


def run(rows):
    day,first,second,features,targets = [np.asarray(x) for x in zip(*rows)]
    keys = [r.split("\t")[0] for r in Path(__file__).with_name("ideas.tsv").read_text().splitlines()]
    for j,key in enumerate(keys):
        f,y = features[:,j], targets[:,j]
        binary = j not in (2,3,4)
        base = first if j<6 else second
        panel = []
        for d in sorted(set(day)):
            test = day==d
            def loss(z):
                if binary:
                    return np.mean((y[test]-np.clip(z,0,1))**2)
                return np.mean(abs(y[test]-z))
            ref = model(base,y,~test,test)[0]
            update,shift,beta = model(np.c_[base,f],y,~test,test)
            panel.append([loss(ref),loss(update),loss(shift),beta])
        a,b,c,beta = np.mean(panel,axis=0)
        support = len(day)>=40 and len(panel)>=6
        if binary:
            support &= min(Counter(y).get(i,0) for i in (0,1))>=10
        if j<6:
            support &= min(Counter(f).get(i,0) for i in (0,1))>=10
        delta = np.array([u-v for u,v,_,_ in panel])
        status = "открыта"
        if support:
            if a<=b or beta<=0:
                status = "отклонена"
            elif b<=.99*a and b<c and delta.sum()>delta.max():
                status = "кандидат"
        cls = "Брайер" if binary else "MAE"
        print(key,f"{len(day)} серий, {len(panel)} дат. {cls} {a:.7f} → {b:.7f}, сдвиг {c:.7f}.",status,
              f"Коэффициент {beta:+.6f}, улучшение на {sum(delta>0)} датах. " +
              ("Мало случаев." if not support else "Метки из автоматической разметки."),sep="\t")


if __name__=="__main__":
    run(read(Path(sys.argv[1])))
