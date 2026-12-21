"""Apply the frozen per-recording-day selection rule to S19A data."""
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT))
from observations import sample


def fit(x, y, train):
    mu = x[train].mean(axis=0)
    sd = x[train].std(axis=0)
    sd[sd<1e-12]=1
    z = (x-mu)/sd
    t = z[train]
    center = y[train].mean()
    v = y[train]-center
    penalty = np.eye(t.shape[1])*10
    beta = np.linalg.solve(t.T@t+penalty,t.T@v)
    # An augmented least squares solve checks both slopes and predictions.
    second = np.linalg.lstsq(np.vstack((t,np.sqrt(penalty))),
                             np.r_[v,np.zeros(t.shape[1])],rcond=None)[0]
    np.testing.assert_allclose(second,beta,rtol=1e-8,atol=1e-10)
    hold = z[~train]
    predicted = center+hold@beta
    alt = hold.copy()
    alt[:,-1] = np.roll(hold[:,-1],-(len(hold)//2))
    return predicted,center+alt@beta,beta[-1]


def main(which,path,module):
    rows = sample(which,path,module)
    day = np.array([r[0] for r in rows])
    base,marks,out = (np.asarray(a,dtype=float) for a in list(zip(*rows))[3:])
    names = [s.split("\t")[0] for s in (ROOT/which/"ideas.tsv").read_text().splitlines()]
    assert len(names)==marks.shape[1]==out.shape[1]
    for j,name in enumerate(names):
        y = out[:,j]
        x = np.column_stack((base,marks[:,j]))
        binary = type(rows[0][-1][j]) is bool
        table = []
        for d in sorted(set(day)):
            hold = day==d
            def loss(pred):
                if binary:
                    return np.mean((np.clip(pred,0,1)-y[hold])**2)
                return np.mean(abs(pred-y[hold]))
            ref = fit(base,y,~hold)[0]
            pred,shift,beta = fit(x,y,~hold)
            table.append([loss(ref),loss(pred),loss(shift),beta])
            print(name,d,int(hold.sum()),*table[-1],file=sys.stderr)
        a,b,s,c = np.mean(table,axis=0)
        gain = np.array([x-y for x,y,_,_ in table])
        verdict = 'открыта'
        enough = len(day)>=30 and len(table)>=5 and (not binary or min(y.sum(),len(y)-y.sum())>=8)
        if enough:
            if b>=a or c<=0:
                verdict='отклонена'
            elif b<=a*.99 and b<s and sum(gain)>max(gain):
                verdict='кандидат'
        label='Брайер' if binary else 'MAE'
        info=f"Коэффициент {c:+.6f}, выигрыш на {int(sum(gain>0))} из {len(table)} дат."
        if binary:
            info+=f" Событий {int(sum(y))}."
        if not enough:
            info+=" Недостаточный охват."
        print(name, f"{len(day)} случаев. {label} {a:.7f} → {b:.7f}, сдвиг {s:.7f}.",verdict,info,sep="\t")


if __name__=="__main__":
    main(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]))
