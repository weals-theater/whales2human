"""Reviewer sensitivity on the same links, not a new switch test."""
import argparse
from decimal import Decimal as D
from fractions import Fraction
from pathlib import Path
from statistics import mean, median
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import switch_flag as original


def flag(deltas, cut):
    a, b = deltas
    return min(a, b) > cut or max(a, b) < -cut, abs(a) > cut, abs(b) > cut


def counts(edges, cut):
    classes = []
    for label in ('SS', 'RR'):
        v = [flag(e.difference, cut) for e in edges if e.label == label]
        classes.append((len(v), tuple(sum(row[j] for row in v) for j in range(3))))
    (ns, s), (nr, r) = classes
    j = [Fraction(a, ns)-Fraction(b, nr) for a, b in zip(s, r)] if ns and nr else []
    return (ns, s, nr, r), j


def fmt(values):
    return ' '.join(f'{float(j):.6f}' for j in values) or 'no contrast'


def compare(name, sample, sweep=True):
    groups = {day: [e for e in sample if e.day == day] for day in sorted({e.day for e in sample})}
    print(name, 'n', len(sample), 'order joint, A, B')
    for k in range(31) if sweep else [10]:
        cut = D(k)/100
        sizes, pooled = counts(sample, cut)
        by_day = {}
        for date, group in groups.items():
            flow, j = counts(group, cut)
            if j:
                by_day[date] = j
            if k == 10:
                print(date, *flow, 'J', fmt(j))
        equal = list(map(mean, zip(*by_day.values())))
        if k == 10:
            print('pooled', *sizes, 'J', fmt(pooled), 'equal dates', fmt(equal))
            if len(by_day) > 1:
                for skip in by_day:
                    left = [v for d, v in by_day.items() if d != skip]
                    print('omit', skip, fmt(map(mean, zip(*left))))
        if sweep:
            print('cut', f'{cut:.2f}', *sizes, fmt(pooled), 'equal', fmt(equal))


def quality(values, e):
    return min(median(values[i].values()) for i in e.ids) >= 2


def score(edges):
    return [e for e in edges if e.difference is not None and e.label in ('SS', 'RR')]


def relaxed(root, raw, kept, values):
    # Only test the gap tolerance. Preserve the exact unique (REC, onset) key.
    spare = {i for x in kept for i in x} - set(values)
    result = values.copy()
    rows = list(original.csv_rows(root / 'S19A/roles.csv'))
    for i in sorted(spare):
        x = raw[i]
        hits = [r for r in rows if r['REC'] == x['REC'] and D(r['TsTo']) == D(x['TsTo'])]
        if len(hits) != 1 or int(x['nClicks']) != int(hits[0]['nClicks']):
            continue
        r = hits[0]
        err = max(abs(a-b) for a, b in zip(original.ipi.intervals(x), original.ipi.intervals(r)))
        if err <= D('0.000001'):
            print('rejoined row', i, 'max gap difference s', err)
            fields = [D(r[f'IPI{k}'] or '0') for k in range(1, 41)]
            result[i] = {k: v for k, v in enumerate(fields, 1) if v.is_finite() and 0 < v != 65535}
    return result


def main(root):
    kept, old = original.match(root)
    raw = dict(enumerate(original.csv_rows(root/'S01/sperm-whale-dialogues.csv'), 2))
    values = original.join(root, raw, kept)
    full = score(original.opportunities(raw, kept, old, values))
    for name, group in [('primary', [e for e in full if e.old < 2]), ('all', full)]:
        compare(name, group)
        good = [e for e in group if quality(values, e)]
        print('dropped', [e.ids for e in group if not quality(values, e)])
        compare(name+' >=2 ms', good)
    for e in full:
        a, b, c, d = [median(list(map(float, values[i].values()))) for i in e.ids]
        binary = (c-a, d-b)
        if flag(e.difference, D('.10')) != flag(binary, .10):
            print('float contrast', e.ids, e.label, *e.difference, *binary,
                  flag(e.difference, D('.10')), flag(binary, .10))
    alt = relaxed(root, raw, kept, values)
    wider = score(original.opportunities(raw, kept, old, alt))
    ids = {e.ids for e in full}
    print('new edges', [(e.ids, e.label) for e in wider if e.ids not in ids])
    compare('relaxed primary', [e for e in wider if e.old < 2], False)
    compare('relaxed all', wider, False)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    main(parser.parse_args().root)
