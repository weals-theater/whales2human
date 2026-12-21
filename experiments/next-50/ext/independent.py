"""Independent accounting checks on the three pinned inputs. No screen imports."""
from collections import Counter, defaultdict
from csv import reader
from decimal import Decimal
from hashlib import sha256
from io import TextIOWrapper
from pathlib import Path
from statistics import mean, median
import sys
from zipfile import ZipFile

import rdata


def verify(path, expected):
    if sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(path)
    return path


def ms(value):
    return int(round(Decimal(str(value))*1000))


def verify_budget(folder):
    archive = verify(folder/'buzz.zip', '2b11e1a81e552916a49a3a494ad588dddaa992a8d728b25bd2f1cdc9897b7be5')
    hist = verify(folder/'Manuscript_mtab_etab.Rd',
                  '966fe64865e55ed970cfd2e1cc54f271b9daa00dc8ae6b5764fcb9c5e06860bb')
    rows = rdata.read_rda(hist)['mtab']
    grids = defaultdict(dict)
    for device, start, n, buzz, regular in rows[
            ['Tag_ID','sfromtot','nBUZZ','BUZZ_prop','RC_prop']].dropna().itertuples(index=False, name=None):
        grids[device][ms(start)] = (n, round(Decimal(str(buzz))*1000, 6), round(Decimal(str(regular))*1000, 6))
    hits = defaultdict(list)
    devices = set()
    with ZipFile(archive) as z, z.open('IsojunnoMiller_2018_btab.csv') as raw:
        table = reader(TextIOWrapper(raw))
        assert next(table)[1:4] == ['ind', 'sfromtot', 'duration']
        for row in table:
            tag = row[1]
            if not tag.startswith('sw'):
                continue
            devices.add(tag)
            phase = min(grids[tag]) % 60000
            t, w = ms(row[2]), ms(row[3])
            edge = t-((t-phase) % 60000)
            for left in range(edge, t+w, 60000):
                hits[tag, left].append((t-left, left+60000-t-w))
    counts = Counter()
    by = defaultdict(list)
    for tag in sorted(devices):
        for minute, (n, duration, search) in grids[tag].items():
            if n != 1 or search <= 0 or duration <= 0:
                continue
            matches = hits[tag, minute]
            if len(matches) != 1:
                counts['other or absent'] += 1
                continue
            before, after = matches[0]
            if min(before, after) < 0:
                counts['crossing'] += 1
                continue
            if duration+search > 61000 or abs(60000-before-after-duration) > 1000:
                counts['duration'] += 1
                continue
            by[tag].append([int(search > before+guard and search > after+guard)
                            for guard in [1000, 2000]])
    print('split-budget', dict(counts))
    print('tags', len(by), 'minutes', sum(map(len, by.values())))
    for i in (0, 1):
        total = sum(v[i] for xs in by.values() for v in xs)
        own = [mean(v[i] for v in xs) for xs in by.values()]
        print('margin', i+1, 'count', total, 'equal tags', round(mean(own), 9))


def verify_meters(folder):
    path = verify(folder/'Supplementary_data.Rdata',
                  'aba021b76f73f759ac98bc435e85faaca4320812a3526502917365b6cbdbd7b8')
    grid = defaultdict(dict)
    table = rdata.read_rda(path)['mtab']
    for device, t, depth, n in table[['ind','datetime','depth_first','fluken']].itertuples(index=False, name=None):
        if device[5:8] in ('248', '250'):
            grid[device][ms(t)] = (float(depth), float(n))

    def integral(stream, t, end):
        total = 0
        for u in sorted(stream):
            if u >= end:
                break
            left = max(t, u)-u
            right = min(end, u+60000)-u
            if left >= right:
                continue
            d0, d1 = stream[u][0], stream[u+60000][0]
            total += (right-left)*d0+(right**2-left**2)*(d1-d0)/120000
        return total/(end-t)

    for group in ('248', '250'):
        a, b = [grid['sw19_'+group+suffix] for suffix in 'ab']
        lo = max(min(a), min(b))
        end = min(max(a), max(b))+60000
        differences = []
        for t in range(lo+60000, end-1800000+1, 1800000):
            differences.append(integral(a, t, t+1800000)-integral(b, t, t+1800000))
        for n in [6, 3]:
            d = median(differences[:n])
            errors = [abs(v-d) for v in differences[n:]]
            print('pressure-sum', group, n, sum(v <= 1 for v in errors), len(errors),
                  round(median(errors), 7), round(max(errors), 7))
        ratios = []
        for t in range(lo, end-600000+1, 600000):
            x, y = [[z[k][1] for k in sorted(z) if t <= k < t+600000] for z in (a, b)]
            if len(x) != 10 or len(y) != 10:
                continue
            norm = sum(abs(i-j) for i, j in zip(x, y))
            if norm:
                ratios.append(abs(sum(x)-sum(y))/norm)
        print('stroke-pool', group, len(ratios), median(ratios))


if __name__ == '__main__':
    directory = Path(sys.argv[1])
    verify_budget(directory)
    verify_meters(directory)
