"""Retrospective denominator audit of T-131 on S01. See continuation-tail-plan.md."""
import argparse
import csv
import hashlib
import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import continuation as parent
import next_role_agreement as pair

S01 = 'S01/sperm-whale-dialogues.csv'
S19 = 'S14/dswp-2014-2016-retagged-maor-2025.csv'
# Suspected detachment flags in dive.py, not acoustic endpoints.
FLAG = dict(zip('106a 114b 119b 061b 078a 085a 090b'.split(),
                [30655, 23390, 31620, 26830, 35600, 34260, 32485]))
NS = 10**9


def read(p):
    with p.open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write(out, name, rows):
    if not rows:
        return
    with (out / (name + '.csv')).open('w', newline='') as f:
        wr = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator='\n')
        wr.writeheader()
        wr.writerows(rows)


def by(rows, field):
    result = defaultdict(list)
    for r in rows:
        result[r[field]].append(r)
    return result


def recover(recs, out):
    """Evaluate B even where the parent gate abstained. Keep every denominator."""
    windows, flow = [], []
    per_tag = defaultdict(list)
    for (_, rec), calls in recs.items():
        per_tag[rec[2:6]].extend((s, rec, line) for s, _, _, line in calls)
    for (d, rec), seq in sorted(recs.items()):
        tag = rec[2:6]
        calls = sorted(seq)
        for j in range(1, len(calls)):
            sb, b, gb, ib = calls[j-1]
            sa, a, ga, ia = calls[j]
            if a == b:
                continue
            lag = sa - (sb + sum(gb))
            t = sa + sum(ga)
            h = t + 10
            status = 'parent'
            if lag < 0:
                status = 'overlap'
            elif lag > 8:
                status = 'late'
            elif min(len(ga), len(gb)) < 2:
                status = 'short'
            elif any(role == b and sb < s <= t for s, role, _, _ in calls[j:]):
                status = 'already'
            elif calls[-1][0] < h:
                status = 'tail'
            flow.append(dict(date=d, rec=rec, B=ib, A=ia, status=status))
            if status not in ('parent', 'tail'):
                continue
            after = [(s, role, n) for s, role, _, n in calls if t < s <= h]
            responses = [(s, n) for s, role, n in after if role == b]
            nxt = sorted((s, n) for s, name, n in per_tag[tag] if name != rec and t < s <= h)
            windows.append(dict(date=d, tag=tag, rec=rec, B=ib, A=ia, role_B=b, role_A=a,
                                match=parent.match(ga,gb), included=int(status=='parent'),
                                y=int(bool(responses)), B_start=sb, A_start=sa, t=round(t,9),
                                h=round(h,9), first_B=responses[0][1] if responses else '',
                                wait_B_s=round(responses[0][0]-t,9) if responses else '',
                                any_in_window=len(after), other_REC_lines=' '.join(str(n) for _,n in nxt),
                                last_mark_s=calls[-1][0], last_minus_h_s=round(calls[-1][0]-h,9),
                                release_flag_s=FLAG[tag], reaches_buffer=int(h>=FLAG[tag]-30)))
    write(out, 'flow', flow)
    op = parent.opportunities(recs, Counter())
    assert {(r['row'],r['m'],r['y']) for r in op} == {
        (r['A'],r['match'],r['y']) for r in windows if r['included']}
    print('flow', Counter(r['status'] for r in flow))
    return windows


def intervals(tag, materials):
    """Diagnostic intervals, all half-open. Never evidence of complete review."""
    for name, records in materials.items():
        for d, lo, hi, uid in records:
            if d == tag:
                yield name, lo, hi, uid


def inventory(root):
    folder = HERE / 'recipient'
    indexed = [(r['tag'], float(r['start_s']), float(r['end_s']), r['clip'])
               for r in read(folder/'wham.csv')]
    jobs = [(r['tag'], float(r['start_s'])+5, float(r['end_s_exclusive'])-5, r['clip_id'])
            for r in read(folder/'blind-cuts.csv')]
    broad = [(r['tag'], float(r['start_seconds']), float(r['end_seconds_exclusive']), r['window_id'])
             for r in read(folder/'windows.csv')]
    p = root / S19
    if hashlib.sha256(p.read_bytes()).hexdigest() != pair.S19A:
        raise ValueError(S19)
    # #748/#890 hypothesized ordering. The source does not provide clip clocks.
    raw = dict(enumerate(read(p)[:218], 2))
    first = {}
    for i, r in raw.items():
        assert r['Tag']=='sw061b'
        first.setdefault(r['REC'], i)
    order = sorted(raw, key=lambda i:(first[raw[i]['REC']], int(raw[i]['Whale']), i))
    clips = [c for c in range(1204,1423) if c != 1390]
    nominal = []
    for i, c in zip(order, clips, strict=True):
        r = raw[i]
        l = float(r['TsTo']) - .5
        nominal.append(('061b', round(l,9), round(l+1+float(r['Duration']),9), str(c)))
    assert (len(indexed),len(nominal),len(jobs),len(broad)) == (47,218,56,134)
    return dict(indexed=indexed, nominal=nominal, proposed_review=jobs, broad=broad)


def union(xs):
    result = []
    for a,b in sorted(xs):
        if a >= b:
            raise ValueError('empty or reversed interval')
        if not result or result[-1][1] < a:
            result.append([a,b])
        else:
            result[-1][1] = max(b,result[-1][1])
    return result


def evidence(t,h,mask):
    """Target (t,h]. Input spans [lo,hi), ends are instants. Unknown by default."""
    def full(k):
        return any(a<=t and h<b for a,b in union(mask.get(k,[])))
    def hit(k):
        return any(a<=h and b>t for a,b in mask.get(k,[]))
    bad = dict(gap_documented=int(hit('gap')), eof_documented=int(any(
               t<e<=h for e in mask.get('eof',[]))), poor_documented=int(hit('poor')))
    audio = full('audio') and not (bad['gap_documented'] or bad['eof_documented'])
    qc = full('usable') and not bad['poor_documented']
    review = full('review_B')
    return dict(**bad, continuity='verified' if audio else 'unknown',
                quality='usable' if qc else ('poor' if bad['poor_documented'] else 'unknown'),
                review='complete' if review else 'unknown', verified=int(audio and qc and review))


def coverage(recs, windows, root, out):
    materials = inventory(root)
    segments, recordings = [], []
    per_rec = by(windows,'rec')
    # No released continuous-audio/sample, dropout, EOF, usable-quality or
    # complete B-review masks in the scoped inventory. Do not infer them.
    masks = {}
    for (day,rec), calls in sorted(recs.items()):
        tag = rec[2:6]
        seq = per_rec[rec]
        diagnostics = list(intervals(tag,materials))
        for w in seq:
            t,h = w['t'],w['h']
            ev = evidence(t,h,masks.get((rec,w['role_B']),{}))
            w.update(ev)
            cuts = {t,h}
            for _,a,b,_ in diagnostics:
                cuts.update(x for x in (a,b) if t<x<h)
            edges = sorted(cuts)
            sums = Counter()
            for l,r in zip(edges,edges[1:]):
                ids = {}
                for kind in materials:
                    active = [i for k,a,b,i in diagnostics if k==kind and a<=l and b>=r]
                    ids[kind] = ' '.join(active)
                    if active:
                        sums[kind] += r-l
                segments.append(dict(rec=rec,A=w['A'],lo_s=l,hi_s=r,**ids,**ev))
            for k in materials:
                w[k+'_s'] = round(sums[k],9)
                w[k+'_full'] = int(any(l<=t and h<r for l,r in union(
                    [(a,b) for name,a,b,i in diagnostics if name==k])))
                w[k+'_ends'] = sum(name==k and t<b<=h for name,a,b,i in diagnostics)
        parts = union([(w['t'],w['h']) for w in seq])
        recordings.append(dict(date=day,tag=tag,rec=rec,starts=len(calls),
                               first_mark_s=min(c[0] for c in calls),last_mark_s=max(c[0] for c in calls),
                               n=len(seq),parent=sum(w['included'] for w in seq),
                               parent_unmarked=sum(w['included'] and not w['y'] for w in seq),
                               tail_positives=sum(not w['included'] and w['y'] for w in seq),
                               target_union_s=round(sum(b-a for a,b in parts),9),
                               dropout_log='unavailable',audio_eof='unavailable',
                               quality_mask='unavailable',complete_B_review='unavailable',
                               verified=sum(w['verified'] for w in seq)))
    write(out,'recordings',recordings)
    write(out,'segments',segments)
    write(out,'diagnostic_ranges',[dict(source=k,tag=d,lo_s=l,hi_exclusive_s=r,id=i)
          for k,rs in materials.items() for d,l,r,i in rs if d in parent.DEV])
    write(out,'windows',windows)
    write(out,'tail_positives',[w for w in windows if not w['included'] and w['y']])
    totals = []
    for title, rows in cohorts(windows).items():
        for label, subset in [('all',rows),('unmarked',[r for r in rows if not r['y']])]:
            summary = dict(sample=title,group=label,n=len(subset),recordings=len(by(subset,'rec')),
                           verified=sum(r['verified'] for r in subset),
                           any_other_REC=sum(bool(r['other_REC_lines']) for r in subset),
                           overlaps_buffer=sum(r['reaches_buffer'] for r in subset))
            for k in materials:
                summary[k+'_partial']=sum(r[k+'_s']>0 and not r[k+'_full'] for r in subset)
                summary[k+'_full']=sum(r[k+'_full'] for r in subset)
                summary[k+'_edge']=sum(r[k+'_ends']>0 for r in subset)
            totals.append(summary)
    write(out,'coverage',totals)
    # One request per REC and target role. Keep the operator key from raters.
    requests=[]
    for (rec,role), rows in sorted(pair.group([w for w in windows if not w['y']],
                                             lambda w:(w['rec'],w['role_B'])).items()):
        for a,b in union([(w['t'],w['h']) for w in rows]):
            targets=[w for w in rows if a<=w['t'] and w['h']<=b]
            requests.append(dict(rec=rec,target_role=role,after_s=a,through_s=b,
                                 parent_A=' '.join(str(w['A']) for w in targets if w['included']),
                                 tail_A=' '.join(str(w['A']) for w in targets if not w['included']),
                                 sample_clock='missing',dropout_log='missing',audio_end='missing',
                                 validated_quality='missing',review_B='missing',source_map='missing'))
    write(out,'missing_evidence',requests)
    examples={81:'early mark at last start',145:'indexed clips only partial',181:'nominal clips only partial',
              629:'no marked start inside',962:'inside proposed review',1852:'very short marked latency',
              2448:'paired labels merge',2554:'timing and count agree but gaps differ',
              3179:'release flag inside',3229:'after release flag',3520:'single flip, role link fails'}
    write(out,'counterexamples',[dict(reason=examples[w['A']],**w) for w in windows if w['A'] in examples])


def cohorts(ws):
    return dict(parent=[w for w in ws if w['included']], tail=[w for w in ws if not w['included']],
                pre_gate=ws, verified_parent=[w for w in ws if w['included'] and w['verified']])


def witnesses(ws,out):
    """An interior point can preserve existing qualifying adjacencies.
    No claim about the population of triggers after reannotation.
    """
    result=[]
    for rec,seq in by(ws,'rec').items():
        unknown=[w for w in seq if not w['y']]
        for a,b in combinations(unknown,2):
            if a['role_B']==b['role_B']:
                assert max(a['t'],b['t']) >= min(a['h'],b['h'])
        for w in unknown:
            avoid = [(r['B_start'],r['t'] if r['role_B']==w['role_B'] else r['A_start'])
                     for r in seq]
            lo,hi=w['t'],w['h']
            cuts=sorted({lo,hi}|{v for a,b in avoid for v in (a,b) if lo<v<hi})
            free=[(a,b) for a,b in zip(cuts,cuts[1:]) if not any(
                l<=(a+b)/2<=h for l,h in avoid)]
            l,r=max(free,key=lambda it:it[1]-it[0])
            result.append(dict(rec=rec,A=w['A'],role_B=w['role_B'],free_from=l,free_to=r,
                               hypothetical_s=round((l+r)/2,10),included=w['included']))
    write(out,'hypothetical',result)


def weights(rows):
    den=F(0)
    coefficients={}
    dayweights={}
    for d,seq in by(rows,'date').items():
        n1=sum(r['match'] for r in seq)
        n0=len(seq)-n1
        wd=F(n1*n0,len(seq))
        dayweights[d]=wd
        den+=wd
        for r in seq:
            coefficients[r['A']]=F(n0 if r['match'] else -n1,len(seq))
    if den:
        return ({i:w/den for i,w in coefficients.items()}, {d:v/den for d,v in dayweights.items()})
    return {},{}


def pp(v):
    return round(100*float(v),9) if v is not None else 'NA'


def summarize(name,scope,rows,free=None):
    a,n,b,m = [sum(r['y'] if success else 1 for r in rows if r['match']==g)
                for g in (1,0) for success in (1,0)]
    c,_=weights(rows)
    point=sum((c[r['A']]*r['y'] for r in rows),F(0)) if c else None
    u=[c[r['A']] for r in rows if not r['y'] and not r['verified']
       and (free is None or free==r['included'])] if c else []
    lo=point+sum(min(v,0) for v in u) if c else None
    hi=point+sum(max(v,0) for v in u) if c else None
    return dict(sample=name,scope=scope,n=len(rows),recs=len(by(rows,'rec')),
                yes_match=a,n_match=n,yes_other=b,n_other=m,unmarked=n+m-a-b,
                pooled_pp=pp(F(a,n)-F(b,m) if n*m else None),MH_pp=pp(point),
                lower_pp=pp(lo),upper_pp=pp(hi))


def bounds(ws,out):
    groups=cohorts(ws)
    summary=[]
    frontier=[]
    for name,rows in groups.items():
        s=summarize(name,'all',rows)
        summary.append(s)
        print(s)
        if not rows:
            continue
        for day in sorted(parent.DEV.values()):
            summary.append(summarize(name,day,[w for w in rows if w['date']==day]))
            summary.append(summarize(name,'omit_'+day,[w for w in rows if w['date']!=day]))
        summary.append(summarize(name,'omit_release_buffer',[w for w in rows if not w['reaches_buffer']]))
        c,_=weights(rows)
        point=sum(c[r['A']]*r['y'] for r in rows)
        for arm in (0,1):
            eligible=sorted((r for r in rows if r['match']==arm and not r['y'] and not r['verified']),
                            key=lambda r:(-abs(c[r['A']]),r['A']))
            effects=[c[r['A']] for r in eligible]
            for k in range(len(effects)+1):
                frontier.append(dict(sample=name,arm=arm,k=k,
                    last_A=eligible[k-1]['A'] if k else '',base_pp=pp(point),
                    add_k_largest_pp=pp(point+sum(effects[:k])),
                    add_k_smallest_pp=pp(point+sum(effects[len(effects)-k:])),
                    extreme_after_k_largest_verified_absent_pp=pp(point+sum(effects[k:])),
                    only_last_added_pp=pp(point+effects[k-1]) if k else 'NA'))
    for free in (0,1):
        summary.append(summarize('pre_gate','vary_parent_only' if free else 'vary_tail_only',ws,free))
    write(out,'bounds',summary)
    write(out,'frontier',frontier)
    mix=[]
    for weight_set in ('parent','pre_gate'):
        ww=weights(groups[weight_set])[1]
        for rate_set in ('parent','pre_gate'):
            total=F(0)
            for d,seq in by(groups[rate_set],'date').items():
                if ww[d]:
                    c,_=weights(seq)
                    assert c
                    total+=ww[d]*sum(c[r['A']]*r['y'] for r in seq)
            mix.append(dict(weights=weight_set,rates=rate_set,MH_pp=pp(total)))
    write(out,'mix',mix)


def brackets(clean,ws,outer=False):
    links=defaultdict(list)
    used=set()
    for a,b in clean:
        used.update((a.line,b.line))
        if b.tag[2:] in parent.DEV:
            a,b=b,a
        if a.tag[2:] in parent.DEV:
            links[a.rec,b.rec].append((a,b))
    result=[]
    for w in sorted(ws,key=lambda w:w['A']):
        if not w['included']:
            continue
        t,h=round(w['t']*NS),round(w['h']*NS)
        for (rec,other),seq in sorted(links.items()):
            if rec!=w['rec']:
                continue
            ls=sorted(seq,key=lambda p:p[0].start)
            left=[p for p in ls if p[0].start<=t]
            right=[p for p in ls if p[0].start>h]
            if not left or not right:
                continue
            a,b=left[0 if outer else -1]
            u,v=right[-1 if outer else 0]
            if b.start>=v.start:
                continue
            result.append(dict(clock='outer' if outer else 'nearest',rec=rec,second=other,
                            A=w['A'],y=w['y'],t=w['t'],h=w['h'],left=a.line,left2=b.line,
                            right=u.line,right2=v.line))
    return result,used


def links(p,q,strict,shift):
    cand=[(a,b) for a in p for b in q if len(a.gaps)==len(b.gaps)
          and abs(p[a]-q[b]-shift*NS)<=NS//10
          and (not strict or pair.gap_error(a,b)<=NS//1000)]
    count=Counter(m for e in cand for m in e)
    unique=[(a,b) for a,b in cand if count[a]==count[b]==1]
    return unique, len(count)-2*len(unique)


def compare_pairs(marks,ws,out):
    rows={m.line:m for m in marks}
    recs=pair.group([m for m in marks if m.valid and len(m.gaps)>=2], lambda m:m.rec)
    windows,metrics,details=[],[],[]
    clean=pair.anchors(marks,pair.crowded(marks))
    for outer in [False,True]:
        bs,used=brackets(clean,ws,outer)
        windows.extend(bs)
        for sample in ('all','unmarked'):
            bundle=pair.group([z for z in bs if sample=='all' or not z['y']],lambda z:(z['rec'],z['second']))
            for (rec,other),seq in bundle.items():
                pp1,qq1={},{}
                for z in seq:
                    a,b,u,v=(rows[z[k]] for k in ('left','left2','right','right2'))
                    t,h=round(z['t']*NS),round(z['h']*NS)
                    for x in recs[rec]:
                        if t<x.start<=h:
                            pp1.setdefault(x,x.start)
                    for x in recs[other]:
                        s=a.start+F((x.start-b.start)*(u.start-a.start),v.start-b.start)
                        if t<s<=h:
                            qq1.setdefault(x,s)
                # If projections overlap, keep the earliest A row's estimate.
                for drop in (False,True):
                    p={x:t for x,t in pp1.items() if not drop or x.line not in used}
                    q={x:t for x,t in qq1.items() if not drop or x.line not in used}
                    for strict in (True,False):
                        meta=dict(clock=seq[0]['clock'],sample=sample,rec=rec,second=other,
                                  omit_clean=int(drop),rule='strict' if strict else 'time_count')
                        for shift in range(-10,11):
                            hits,ambiguous=links(p,q,strict,shift)
                            metrics.append(dict(**meta,shift_s=shift,windows=len(seq),primary=len(p),
                                                secondary=len(q),matches=len(hits),ambiguous_marks=ambiguous))
                            if shift or drop or strict:
                                continue
                            for i,j in hits:
                                details.append(dict(**meta,first_line=i.line,second_line=j.line,
                                    clean_anchor=int(i.line in used or j.line in used),nclicks=len(i.gaps)+1,
                                    dt_ms=round(float((p[i]-q[j])/10**6),6),
                                    max_gap_error_ms=pair.gap_error(i,j)/10**6,
                                    duration_difference_ms=(sum(i.gaps)-sum(j.gaps))/10**6))
    write(out,'brackets',windows)
    write(out,'paired_by_rec',metrics)
    write(out,'timing_count_pairs',details)
    key=('clock','sample','omit_clean','rule','shift_s')
    pooled=[]
    for combo,seq in pair.group(metrics,lambda r:tuple(r[k] for k in key)).items():
        pooled.append(dict(zip(key,combo)) | {k:sum(r[k] for r in seq)
                      for k in ('windows','primary','secondary','matches','ambiguous_marks')})
    write(out,'paired',pooled)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',type=Path)
    parser.add_argument('output',type=Path)
    args=parser.parse_args()
    out=args.output
    out.mkdir(parents=True,exist_ok=False)
    recs=parent.load_s01(args.data,parent.DEV)
    ws=recover(recs,out)
    coverage(recs,ws,args.data,out)
    witnesses(ws,out)
    bounds(ws,out)
    compare_pairs(list(pair.read(args.data/S01,pair.S01)),ws,out)


if __name__=='__main__':
    main()
