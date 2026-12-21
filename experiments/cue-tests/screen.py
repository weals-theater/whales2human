"""Replay all 50 exploratory comparisons. Supply two external input folders."""
from collections import defaultdict, Counter
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE))
import motion
import handoff
import continuation


def fit(x,y,train,test):
    mu = x[train].mean(axis=0)
    sd = x[train].std(axis=0)
    sd[sd<1e-12] = 1.
    m = y[train].mean()
    z = (x-mu)/sd
    a = z[train]
    b = np.linalg.solve(a.T@a+10*np.eye(len(sd)), a.T@(y[train]-m))
    # Check in the original units, separately estimating the intercept.
    raw = np.c_[np.ones(train.sum()),x[train]]
    pen = np.diag(np.r_[0.,np.sqrt(10)*sd])
    v = np.linalg.lstsq(np.vstack((raw,pen)),np.r_[y[train],np.zeros(len(sd)+1)],rcond=None)[0]
    pred = m+z[test]@b
    np.testing.assert_allclose(pred,v[0]+x[test]@v[1:],rtol=1e-7,atol=1e-8)
    return pred,b[-1],z[test,-1]


def assess(rows,domain,key):
    src,day,xx,cue,yy = zip(*rows)
    binary = isinstance(yy[0],bool)
    assert all(isinstance(q,bool)==binary for q in yy)
    x = np.column_stack((np.asarray(xx,float),cue))
    y = np.asarray(yy,float)
    d,src = np.array(day),np.array(src)
    h = src==domain
    dates = sorted(set(d[h]))
    assert np.isfinite(x).all() and np.isfinite(y).all()
    if len(dates)<2:
        return 'открыта',f'{domain} n={int(h.sum())}, дат {len(dates)}.','Мало дат.'
    rows = []
    cross = len(set(src))>1
    blocks = [h] if cross else [h & (d==t) for t in dates]
    for test in blocks:
        train = ~test
        base = fit(x[:,:-1],y,train,test)[0]
        full,slope,f = fit(x,y,train,test)
        fixed = y[train].mean() if binary else np.median(y[train])
        for date in sorted(set(d[test])):
            ix = d[test]==date
            actual = y[test][ix]
            alt = full[ix] + slope*(np.roll(f[ix],-(len(actual)//2))-f[ix])
            def loss(z):
                err = np.clip(z,0,1)-actual if binary else z-actual
                return np.mean(err**2 if binary else abs(err))
            scores = [loss(z) for z in (base[ix],full[ix],alt,fixed)]
            rows.append(scores+[slope])
            print(key,domain,date,len(actual),*scores,slope,file=sys.stderr,sep='\t')
    a,b,c,e,s = np.mean(rows,axis=0)
    gains = np.array([x[0]-x[1] for x in rows])
    minimum = (gains.sum()-max(gains))/(len(gains)-1)
    enough = h.sum()>=30 and len(dates)>=5 and (not binary or min(sum(y[h]),sum(1-y[h]))>=8)
    status = 'открыта'
    if enough:
        if b>=a or s<=0:
            status = 'отклонена'
        elif b<=.99*a and b<min(c,e) and minimum>0:
            status = 'кандидат'
    label = 'Брайер' if binary else 'MAE'
    values = f'{domain} n={h.sum()}, {label} {a:.7f} → {b:.7f}, сдвиг {c:.7f}, константа {e:.7f}.'
    info = f'{domain} выигрыш на {sum(gains>0)} из {len(gains)} дат, коэффициент {s:+.6f}, минимум без одной даты {minimum:+.7f}.'
    if binary:
        info+=f' Событий {int(y[h].sum())}.'
    if not enough:
        info+=' Мало данных.'
    return status,values,info


def main(data,archive):
    header = 'Номер Набор Ключ Вопрос Выборка Предсказание Контроль Ближайшая_работа Результат Вердикт Ограничение'
    print(header.replace(' ','\t').replace('_',' '))
    i = 0
    for group in ('motion','handoff','islands','crossing'):
        samples = defaultdict(list)
        records = (motion.cases(data) if group=='motion' else handoff.cases(data)
                   if group=='handoff' else continuation.cases(archive,group))
        for tag,day,key,x,c,y in records:
            samples[key].append((tag,day,x,c,y))
        for line in (HERE/(group+'.tsv')).read_text().splitlines():
            i+=1
            key = line.split('\t')[0]
            rows = samples.pop(key)
            counts = Counter(r[:2] for r in rows)
            kept = [r for r in rows if counts[r[:2]]>1]
            print('eligibility',key,len(rows),len(kept),file=sys.stderr)
            domains = sorted({r[0] for r in rows})
            if group=='crossing':
                assert domains==['S01','S02']
            status,values,info = zip(*(assess(kept,s,key) for s in domains))
            result = ('отклонена' if 'отклонена' in status else
                      'кандидат' if set(status)=={'кандидат'} else 'открыта')
            print(i,group,line,' '.join(values),result,' '.join(info),sep='\t')
        assert not samples
    assert i==50


if __name__=='__main__':
    main(*map(Path,sys.argv[1:]))
