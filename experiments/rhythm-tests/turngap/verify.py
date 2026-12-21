"""Check mass by piecewise integration and each score by original-unit QR."""
from collections import Counter
from fractions import Fraction
from math import log, sqrt
from pathlib import Path
from statistics import fmean, median, pstdev
import sys

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parent))
from screen import read, triples, mass


def measured(g):
    # Integrate from the left endpoint up to each break, then difference.
    n = len(g)
    cdf = [Fraction(0)]
    for k in range(1,4):
        i,r = divmod(n*k,4)
        cdf.append((sum(g[:i])+Fraction(r,4)*g[i])/sum(g))
    cdf.append(Fraction(1))
    values = [y-x for x,y in zip(cdf,cdf[1:])]
    assert values==mass(g)
    return values


def contrasts(one,two,h,output):
    a,b,c,d = (v-u for v,u in zip(one,two))
    assert a+b+c+d==0
    return [a,d,-a-d,a-d,-b-d,c-b,
            sum(max(0,x) for x in (a,b,c,d)),abs(a)+abs(a+b)+abs(d),
            abs(d-a),max(a,b,c,d),d-c if output else a-b,
            -(c+d) if output else -(a+b)][h]


def model(xs,ys):
    scale = [s if s>=1e-12 else 1 for s in map(pstdev,zip(*xs))]
    matrix = [[1,*v] for v in xs]
    penalty = np.diag([0]+[sqrt(10)*s for s in scale])
    q,r = np.linalg.qr(np.vstack((matrix,penalty)))
    beta = np.linalg.solve(r,q.T@np.r_[ys,np.zeros(len(penalty))])
    return lambda row: beta[0]+sum(b*v for b,v in zip(beta[1:],row,strict=True)),beta[-1]*scale[-1]


def check(data,k,thin):
    groups = {}
    for day,calls in data.items():
        rows = []
        taken = set()
        for p,a,b in sorted(calls,key=lambda t:(t[-1].start,t[-1].rec,t[-1].row)):
            ids = {p.row,a.row,b.row}
            if thin and taken & ids:
                continue
            taken.update(ids)
            prior,inc,ret = [measured(t.gaps) for t in (p,a,b)]
            initial = [Fraction(1,4)]*4
            history = list(map(float,prior))
            history += [log(a.start-p.start),log(a.start-p.start-sum(p.gaps))]
            for call in (a,p):
                g = call.gaps
                history += list(map(log,(len(g),sum(g),g[-1],g[0])))
            history += [float(contrasts(prior,initial,k,t)) for t in (True,False)]
            rows.append((history,contrasts(inc,prior,k,False),float(contrasts(ret,prior,k,True))))
        if len(rows)>1:
            groups[day] = rows
    results = []
    frequencies = Counter()
    varying = 0
    for d,test in groups.items():
        train = [case for day,examples in groups.items() if day!=d for case in examples]
        y = [v[2] for v in train]
        baseline,_ = model([v[0] for v in train],y)
        augment,slope = model([v[0]+[float(v[1])] for v in train],y)
        rows = []
        varying += len({v[1] for v in test})>=2
        frequencies.update(v[1] for v in test)
        for i,(history,cue,t) in enumerate(test):
            def error(c):
                return abs(augment(history+[float(c)])-t)
            donor = fmean(error(v[1]) for j,v in enumerate(test) if j!=i)
            rows.append([abs(baseline(history)-t),error(cue),donor,abs(median(y)-t),abs(t)])
        results.append([*map(fmean,zip(*rows)),slope])
    gain = [a-b for a,b,*_ in results]
    worst = min(fmean(gain[:j]+gain[j+1:]) for j in range(len(gain)))
    size = frequencies.total()
    return [*map(fmean,zip(*results)),size,len(gain),varying,size-max(frequencies.values()),
            sum(v>0 for v in gain),worst]


if __name__=="__main__":
    src = {day:triples(tags) for day,tags in read(Path(sys.argv[1])).items()}
    scores = Path(__file__).with_name('results.tsv').read_text().splitlines()
    assert len(scores)==12
    for k,line in enumerate(scores):
        key,score,verdict,detail = line.split('\t')
        a,b,c,d,e,s,n,days,v,u,w,o = check(src,k,False)
        x,y,_,_,_,_,t,*_ = check(src,k,True)
        assert f"n={n}, дат {days}. MAE {a:.7f} → {b:.7f}" in score
        assert f"подстановка {c:.7f}, медиана {d:.7f}, ноль {e:.7f}." in score
        assert f"Признак меняется на {v} датах, немодальных значений {u}." in detail
        assert f"Выигрыш на {w} датах, минимум без даты {o:+.7f}, наклон {s:+.6f}." in detail
        assert f"Без повторов n={t}, {x:.7f} → {y:.7f}." in detail
        state = "открыта"
        if min(n/30,v/5,u/8)>=1:
            if b>=a or s<=0:
                state = "отклонена"
            elif all(b<=0.99*z for z in (a,c,d,e)) and o>0 and x>y:
                state = "кандидат"
        assert state==verdict
        print(key,n,t,verdict)
