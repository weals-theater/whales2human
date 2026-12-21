"""Direct run-count audit for the two specific S160W clock configurations."""
from hashlib import sha256
from pathlib import Path
import sys

import numpy as np
import rdata

p = Path(sys.argv[1])/'new-days/data/S160W/Supplementary_data.Rdata'
assert sha256(p.read_bytes()).hexdigest() == 'aba021b76f73f759ac98bc435e85faaca4320812a3526502917365b6cbdbd7b8'
m = rdata.read_rda(p)['mtab']
for pair in ('248', '250'):
    tags = [m[m.ind == 'sw19_'+pair+suffix].sort_values('datetime') for suffix in 'ab']
    left = max(z.datetime.iloc[0] for z in tags)
    right = min(z.datetime.iloc[-1] for z in tags)
    selected = [z[z.datetime.between(left,right)] for z in tags]
    if pair=='248':
        assert np.array_equal(*(z.datetime.to_numpy() for z in selected))
        a,b = (z.BUZZ_pres.to_numpy(float) for z in selected)
        known = np.isfinite(a+b)
        assert np.all(a[known]==b[known])
        print("248 jointly readable, either positive",known.sum(),sum((a==1)|(b==1)))
        continue
    labels = sorted((round(10*row.datetime),int(row.BUZZ_pres)) for z in selected for row in z.itertuples())
    assert labels[0][1] == labels[-1][1] == 0
    assert all(x < y < z and z-x==600 for (x,_),(y,_),(z,_) in zip(labels,labels[1:],labels[2:]))
    lengths, streak = [],0
    for _,flag in labels:
        if flag:
            streak+=1
        elif streak:
            lengths.append(streak)
            streak=0
    assert min(lengths)>=2
    print("250 runs, odd, min starts",len(lengths),sum(k%2 for k in lengths),sum((k+1)//2 for k in lengths))
