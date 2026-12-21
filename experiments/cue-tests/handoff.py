"""S19A handoff rows in date and wearer-return order for the 13 frozen tests."""

import csv
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from itertools import product
from math import log
from pathlib import Path
from statistics import median
from typing import NamedTuple


SEC = 10_000_000
SHA = "17b37605e56a21fb96bff301a2d43c4139693f7def23d4e3801d046026069856"


class Call(NamedTuple):
    row: int
    rec: str
    start: int
    gaps: tuple
    identity: int
    focal: bool
    other: bool
    ipis: tuple

    @property
    def known(self):
        return self.focal and self.identity != 9999

    @property
    def end(self):
        return self.start + sum(self.gaps)


def read(root):
    path = Path(root) / "S19A" / "retag.csv"
    if sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Check S19A input version")
    days = defaultdict(lambda: defaultdict(list))
    with path.open(encoding="utf-8-sig", newline="") as f:
        for row, r in enumerate(csv.DictReader(f), 2):
            d, m, y = r["Date"].replace("מרץ", "03").replace("מאי", "05").split("-")
            day = date(int(y), int(m), int(d))
            tag = r["Tag"]
            if int(tag[2:5]) != day.timetuple().tm_yday:
                raise ValueError(f"Inconsistent date on S19A row {row}")
            n = int(r["nClicks"])
            gaps = tuple(round(float(r[f"ICI{i}"] or 0)*SEC) for i in range(1, min(n, 41)))
            if not 3 <= n <= 41 or min(gaps) <= 0:
                gaps = ()
            identity = int(r["IDN"])
            focal = r["Whale"] == "1" and r["Focal"] == "1.0" and identity > 0
            other = r["Whale"] == "2" and r["Focal"] == "0.0" and identity == 0
            ipis = tuple(float(r[f"IPI{i}"] or 0) for i in range(1, 5))
            call = Call(row, r["REC"], round(float(r["TsTo"])*SEC), gaps,
                        identity, focal, other, ipis)
            days[day.isoformat()][tag].append(call)
    return days


def select(tags):
    # Rank by known wearer calls with 3+ marks, before the fourth-mark gate.
    def rank(tag):
        return sum(c.known and bool(c.gaps) and "_" in c.rec for c in tags[tag])
    return max(sorted(tags), key=rank)


def triples(tags):
    chosen = select(tags)
    # As in T-850 a competing same-date focal credit vetoes the row
    # even if the other tag's recording key lacks a usable suffix.
    local = [x for x in tags[chosen] if x.focal and x.gaps]
    others = [x for tag in tags if tag != chosen for x in tags[tag] if x.focal and x.gaps]
    veto = {x.row for x, y in product(local, others)
            if len(x.gaps) == len(y.gaps) and
            all(abs(u-v) < SEC//500 for u, v in zip(x.gaps, y.gaps))}
    groups = defaultdict(list)
    for c in tags[chosen]:
        if "_" in c.rec:
            groups[c.rec].append(c)
    kept = []
    for calls in groups.values():
        # Retain unknown and invalid rows in the sequence so removal
        # cannot manufacture consecutive starts.
        calls.sort(key=lambda c: (c.start, c.row))
        counts = Counter(c.start for c in calls)
        for p, a, b in zip(calls, calls[1:], calls[2:]):
            if not (p.known and a.other and b.known and p.identity == b.identity):
                continue
            if any(c.row in veto or counts[c.start] != 1 or len(c.gaps) < 3
                   or min(c.gaps[:3]) < SEC//100 for c in (p, a, b)):
                continue
            if p.end >= a.start or b.start-a.end < SEC//20:
                continue
            if max(a.start-p.start, b.start-a.start) > 30*SEC:
                continue
            kept.append((p, a, b))
    return sorted(kept, key=lambda t: (t[2].start, t[2].rec, t[2].row))


def contrasts(p, g):
    """Apply identical transforms to A and B against P's first three gaps."""
    x, y, z = (log(v/SEC) for v in g)
    yield "third-echo", g[2] > max(g[:2])
    yield "minimum-carry", g[2] < min(g[:2])
    yield "back-fold", abs(y-x) - abs(z-x)
    yield "prior-pocket", min(p) <= g[2] <= max(p)
    yield "fourth-cross", g[2] > median(p)
    yield "equalizer", (abs(sum(g[:2])-sum(p[:2])) - abs(sum(g)-sum(p)))/SEC
    yield "last-share", g[2]/sum(g)
    yield "curvature-hop", z - 2*y + x
    yield "midpoint-slip", abs(g[2]-2*g[1]+g[0])/SEC
    yield "tighten-rank", abs(y-x) - abs(z-y)
    yield "median-anchor", -abs(z-(x+y)/2)
    yield "outside-in", abs(y-log(p[1]/SEC)) - abs(z-log(p[2]/SEC))


def cases(root):
    for day, tags in sorted(read(root).items()):
        for p, a, b in triples(tags):
            pg, ag, bg = p.gaps[:3], a.gaps[:3], b.gaps[:3]
            base = [log(v/SEC) for v in (*pg, *bg[:2])]
            for c in (p, a):
                base.extend((log(sum(c.gaps)/SEC), log(len(c.gaps)+1)))
            base.extend((log((a.start-p.start)/SEC), log((b.start-a.end)/SEC)))
            incoming = dict(contrasts(pg, ag))
            for key, target in contrasts(pg, bg):
                yield "S19A", day, key, base, float(incoming[key]), target
            if all(1 <= v <= 10 for v in a.ipis):
                cue = min(a.ipis) - max(a.ipis)
                yield "S19A", day, "pulse-lock", base, cue, -abs(log(bg[2]/bg[1]))
