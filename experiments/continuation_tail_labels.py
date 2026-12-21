"""Exploratory label checks on T-131. Run on the saved output of continuation_tail."""
import sys
from pathlib import Path
from collections import Counter
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).resolve().parent))
from continuation_tail import read, write, pair, links, NS, S01, S19


def crosswalk(rows, marks, other, out):
    index = pair.group(other, lambda m:m.tag)
    recs = pair.group(other, lambda m:m.rec)

    def find(m):
        hits = [z for z in index[m.tag] if abs(m.start-z.start)<=pair.MS and
                len(z.gaps)==2 and len(m.gaps)>=2 and
                max(abs(i-j) for i,j in zip(z.gaps,m.gaps[:2]))<=pair.MS]
        return hits[0] if len(hits)==1 else None

    result=[]
    for w in rows:
        b,a,r=(marks[int(w[k])] if w[k] else None for k in ('B','A','first_B'))
        bb,aa,rr=(find(x) if x else None for x in (b,a,r))
        mapped=bool(bb and aa and bb.rec==aa.rec and b.role==bb.role and a.role==aa.role)
        t=a.start+sum(a.gaps)
        y2='NA'
        if mapped:
            y2=int(any(x.role==bb.role and t<x.start<=t+10*NS for x in recs[aa.rec]))
        result.append(dict(A=a.line,included=w['included'],y=w['y'],S19A_B=bb.line if bb else '',
                           S19A_A=aa.line if aa else '',S19A_first_B=rr.line if rr else '',
                           B_A_mapped=int(mapped),alt_y=y2,
                           valid_first=int(r.valid and len(r.gaps)>=2) if r else '',
                           triple_agrees=int(bool(mapped and rr and rr.rec==aa.rec
                                                    and r.role==rr.role)) if r else ''))
    write(out,'label_check',result)
    print('included,y,alt_y,valid_first,triple_agrees',Counter(
        (z['included'],z['y'],z['alt_y'],z['valid_first'],z['triple_agrees']) for z in result))


def mapped_roles(rows,marks,out):
    recs=pair.group([m for m in marks.values() if m.valid and len(m.gaps)>=2],lambda m:m.rec)
    result=[]
    for z in read(out/'brackets.csv'):
        if z['clock']!='nearest':
            continue
        w=rows[z['A']]
        a,b,u,v=(marks[int(z[k])] for k in ('left','left2','right','right2'))
        p={x:x.start for x in recs[z['rec']]}
        q={x:a.start+Fraction((x.start-b.start)*(u.start-a.start),v.start-b.start)
           for x in recs[z['second']]}
        hits=dict(links(p,q,True,0)[0])
        bb,aa=(hits.get(marks[int(w[k])]) for k in ('B','A'))
        t=round(float(z['t'])*NS)
        status='missing_pair'
        ret='NA'
        if bb and aa:
            if bb.role==aa.role:
                status='merged_roles'
            else:
                status='distinct'
                ret=int(any(t<s<=t+10*NS and x.role==bb.role for x,s in q.items()))
        result.append(dict(A=z['A'],B=w['B'],y=w['y'],second_rec=z['second'],
                           second_B=bb.line if bb else '',second_A=aa.line if aa else '',
                           role_B2=bb.role if bb else '',role_A2=aa.role if aa else '',
                           status=status,second_return=ret))
    write(out,'paired_roles',result)
    print('status,y,second_return',Counter((r['status'],r['y'],r['second_return']) for r in result))


if __name__=='__main__':
    root, out=map(Path,sys.argv[1:])
    ws=read(out/'windows.csv')
    marks={m.line:m for m in pair.read(root/S01,pair.S01)}
    crosswalk(ws,marks,list(pair.read(root/S19,pair.S19A)),out)
    mapped_roles({w['A']:w for w in ws},marks,out)
