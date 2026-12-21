"""#429 at e55f26fb. Post hoc sweep, roll variants and common sign flips by date."""
from pathlib import Path
import sys
import runpy
from itertools import product
import numpy as np
from scipy.spatial.transform import Rotation

r = runpy.run_path(str(Path(__file__).with_name('rank_check.py')))
n = r['N']
degrees = np.arange(180)
R = np.vstack([np.cos(np.radians(degrees)), np.sin(np.radians(degrees))])
NC = 11+2+len(degrees)


def observations(x):
    scores = r['scores'](x, -1)
    a,b = (x[:,k,:] for k in (50,130))
    def orientation(s,z=0):
        return Rotation.from_euler('ZYX', np.column_stack([s[:,2]+z,-s[:,1],s[:,3]]))
    def body(z):
        q=(orientation(a,z).inv()*orientation(b,z)).as_quat()
        return np.degrees(2*np.arctan2(abs(q[:,0]),abs(q[:,3])))
    np.testing.assert_allclose(body(0),body(np.pi/2),atol=1e-9,rtol=0)
    world=(orientation(b)*orientation(a).inv()).as_quat()
    twists=np.degrees(2*np.arctan2(abs(world[:,:2]@R),abs(world[:,3:])))
    plain=abs((np.degrees(b[:,3]-a[:,3])+180)%360-180)
    f=np.vstack([scores,np.log1p(plain),np.log1p(twists.T)])
    return r['rank'](f)[0][1]


def audit(csv,folder,pin):
    files,events=n['inputs'](csv,folder,pin)
    byday={}
    for path in files:
        tag=path.name[5:9]
        x,valid=n['traces'](path,tag)
        for t,row,_,lags in n['allocate'](tag,sorted(events[tag]),3,x,valid):
            ix=[int((t+k)*10) for k in [0]+lags]
            results=[observations(np.array([x[k-130+i:k+1+i] for k in ix])) for i in (0,80)]
            byday.setdefault(path.name[2:8],[]).append(np.array(results))
    dates=sorted(byday)
    count=np.array([len(byday[d]) for d in dates])
    assert (len(dates),count.sum())==(14,131)
    data=np.array([np.sum(byday[d],axis=0) for d in dates])
    signs=np.array(list(product([-1,1],repeat=len(dates))))
    scale=1680*count.sum()
    curves=[]
    for label,m in [('pre',data[:,0]),('post',data[:,1]),('diff',data[:,1]-data[:,0])]:
        obs=m.sum(0)
        null=abs(signs@m)
        # 11 ordinary measures, their absolute deviations, and one twist variant + deviation.
        common=np.r_[0:11,NC:NC+11]
        fixed=np.maximum(null[:,common].max(1)[:,None],
                         np.maximum(null[:,11:NC],null[:,NC+11:]))
        tails=(fixed>=fixed[-1]).sum(0)
        level=obs[11:NC]/scale+(.5 if label!='diff' else 0)
        for i,name in [(0,'body'),(1,'plain'),(2,'axis0'),(92,'axis90')]:
            print(label,name,'rank or change',round(level[i],9),'tail',tails[i],len(signs))
        if label=='pre':
            np.testing.assert_allclose(level[:3],[.6529,.6648,.6769],atol=.00005,rtol=0)
            np.testing.assert_allclose(tails[:3]/len(signs),[.0403,.0166,.0040],atol=.00005,rtol=0)
        if label=='post':
            np.testing.assert_allclose(level[:3],[.5997,.5679,.6413],atol=.00005,rtol=0)
            np.testing.assert_allclose(tails[:3]/len(signs),[.1063,.1063,.0084],atol=.00005,rtol=0)
        maximum=null.max(1)
        print(label,'family',maximum[-1],scale,(maximum>=maximum[-1]).sum(),len(signs),
              'index',np.argmax(abs(obs)), 'axis0 family tail',(maximum>=abs(obs[13])).sum())
        v=level[2:]
        print(label,'min max rank and degree',v.min(),v.argmin(),v.max(),v.argmax(),
              'axes with nominal tail <=.05',(tails[2:]<=.05*len(signs)).sum())
        curves.extend((v,tails[2:]/len(signs)))
        if label=='diff':
            omitted=(obs[13]-m[:,13])/(1680*(count.sum()-count))
            print('omit date axis0 min max',omitted.min(),omitted.max())
            print('by date n and axis0 diff in 1/1680 units',list(zip(dates,count.tolist(),m[:,13].tolist())))
    if len(sys.argv)>4:
        with Path(sys.argv[4]).open('x') as out:
            np.savetxt(out,np.column_stack([degrees,*curves]),fmt='%.12f',
                       header='angle pre p_pre post p_post diff p_diff')
if __name__=='__main__':
    audit(*map(Path,sys.argv[1:4]))
