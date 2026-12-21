"""S782M. Eleven descriptive checks of annotations and repertoire stability."""
import argparse
import csv
import hashlib
import math
import random
from collections import Counter, defaultdict
from dataclasses import dataclass
from datetime import date
from itertools import pairwise
from pathlib import Path
from statistics import fmean, median, quantiles

FILE = "data_MedSpermWhales_AnalysedCodas.csv"
HASH = "67148f6eed6d8373755eabe9409941e4fc033d34c365949d3a77897f5ebe2d71"
SEED = 36782
KEYS = """file-rim flag-run posterior-check trim-library round-clock rank-loss
long-dialect file-split conf-weight unit-memory missing-dialect""".split()
LOSSES = {"conf-weight", "unit-memory"}


@dataclass
class Coda:
    number: int
    day: date
    loc: str
    group: int
    file: str
    typ: int
    gaps: list
    flag: bool
    prob: float
    dialect: str
    unit: str


def read(path):
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError("Unexpected S782M release")
    known = set()
    calls = []
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for r in csv.DictReader(stream):
            day = date(int(r["year"]), int(r["month"]), int(r["day"]))
            assert (day.month, day.day, day.year) == tuple(map(int, r["date"].split("/")))
            n = int(r["codanum"])
            assert n not in known
            known.add(n)
            gaps = [float(r[f"ICI{i}"]) for i in range(1, int(r["nclicks"]))]
            if min(gaps) <= 0:
                continue
            calls.append(Coda(n, day, r["loc"], int(r["grpvar"]), r["file"], int(r["codatype"]),
                              gaps, r["codacontam"] == "contam", float(r["codamax"]),
                              r["dialectname"], r["socunit"]))
    assert len(known) == 5291 and len(calls) == 5290
    return calls


def groupby(rows, key):
    grouped = defaultdict(list)
    for row in rows:
        grouped[key(row)].append(row)
    return grouped


def single(seq):
    values = set(seq)
    assert len(values) == 1
    return next(iter(values))


def flags(fours, add):
    for seq in groupby(fours, lambda c: (c.day, c.loc, c.group, c.file)).values():
        if len(seq) < 5:
            continue
        bits = [c.flag for c in sorted(seq, key=lambda c: c.number)]
        m, n = sum(bits), len(bits)
        add("file-rim", seq[0], (bits[0]+bits[-1])/2, fmean(bits[1:-1]))
        add("flag-run", seq[0], fmean(a and b for a, b in pairwise(bits)), m*(m-1)/(n*(n-1)))


def center(pool, ordered=False):
    vectors = [sorted(c.gaps) if ordered else c.gaps for c in pool]
    return [median(math.log(x) for x in column) for column in zip(*vectors)]


def classify(templates, g):
    v = list(map(math.log, g))
    return min(templates, key=lambda k: (math.dist(v, templates[k]), k))


def library(fours, add):
    for (area, year), test in groupby(fours, lambda c: (c.loc, c.day.year)).items():
        train = [c for c in fours if c.loc != area and c.day.year != year]
        pool = groupby(train, lambda c: c.typ)
        clean = {t: [c for c in seq if not c.flag] for t, seq in pool.items()}
        use = [t for t, seq in clean.items() if len(seq) >= 5]
        if len(use) < 2:
            continue
        plain = {t: center(clean[t]) for t in use}
        full = {t: center(pool[t]) for t in use}
        ranked = {t: center(clean[t], True) for t in use}
        check = defaultdict(lambda: [[], []])
        for c in test:
            if c.typ not in use:
                continue
            guess = classify(plain, c.gaps)
            correct = guess == c.typ
            check[c.day, c.typ][c.prob >= .9].append(correct)
            add("trim-library", c, correct, classify(full, c.gaps) == c.typ)
            add("rank-loss", c, correct, classify(ranked, sorted(c.gaps)) == c.typ)
            # Convert source decimals to nanoseconds before half-up rounding.
            ticks = [round(g*10**9) for g in c.gaps]
            grid = lambda t: ((t+5_000_000)//10_000_000)/100
            marks = [grid(sum(ticks[:k])) for k in range(4)]
            a, b = [v-u for u, v in pairwise(marks)], [grid(x) for x in ticks]
            if min(a+b) > 0:
                add("round-clock", c, classify(plain, a) != guess, classify(plain, b) != guess)
        lookup = {c.day: c for c in test}
        for (day, typ), (low, high) in check.items():
            if low and high:
                add("posterior-check", lookup[day], fmean(high), fmean(low))


def dialect(calls, add):
    summaries = []
    for seq in groupby(calls, lambda c: c.group).values():
        if single(c.loc for c in seq) != "HEL" or single(c.dialect for c in seq) == "NA":
            continue
        long = [c.gaps for c in seq if len(c.gaps) >= 4]
        if len(long) >= 3:
            assert len({c.day.year for c in seq}) == 1
            summaries.append((min(seq, key=lambda c: c.day),
                              median(math.log(v[-1]/median(v[:-1])) for v in long),
                              median(math.log(fmean(v)) for v in long)))
    counts = Counter()
    for c, tail, speed in summaries:
        train = groupby([x for x in summaries if x[0].day.year != c.day.year], lambda x: x[0].dialect)
        if len(train) != 2:
            continue
        cuts = [fmean(median(x[i] for x in seq) for seq in train.values()) for i in (1, 2)]
        counts[c.dialect] += 1
        label = c.dialect == "slow"
        add("long-dialect", c, (tail > cuts[0]) == label, (speed > cuts[1]) == label)
    return counts


def profile(seq, weighted=False):
    counts = Counter()
    for c in seq:
        counts[c.typ] += c.prob if weighted else 1
    total = sum(counts.values())
    return {k: v/total for k, v in counts.items()}


def tv(a, b):
    return sum(abs(a.get(t, 0)-b.get(t, 0)) for t in a.keys() | b.keys())/2


def files(groups, add):
    rng = random.Random(SEED)
    for seq in groups:
        for name, part in groupby(seq, lambda c: c.file).items():
            rest = [c for c in seq if c.file != name]
            n = len(part)
            if n < 3 or len(rest) < 5:
                continue
            observed = profile(part)
            distance = tv(observed, profile(rest))
            simulated = []
            draw = list(seq)
            for _ in range(199):
                rng.shuffle(draw)
                simulated.append(tv(profile(draw[:n]), profile(draw[n:])))
            add("file-split", part[0], distance, fmean(simulated))
            add("conf-weight", part[0], tv(observed, profile(rest, True)), distance)


def units(groups, add):
    entries, by_year = [], defaultdict(lambda: [[], []])
    for seq in groups:
        c = seq[0]
        tag = single(x.dialect for x in seq)
        by_year[c.loc, c.day.year][tag != "NA"].append(fmean(len(x.gaps)==3 for x in seq))
        units = {x.unit for x in seq}
        if (c.loc == "HEL" and len(seq) >= 5 and tag != "NA" and len(units) == 1
                and c.unit and "UNK" not in c.unit.upper()):
            entries.append((c, len(seq), profile(seq)))
    for c, n, p in entries:
        pool = [r for r in entries if r[0].day < c.day and r[0].group != c.group
                and r[0].dialect == c.dialect]
        own = [r for r in pool if r[0].unit == c.unit]
        other = [r for r in pool if r[0].unit != c.unit]
        if own and other:
            a, m, u = min(own, key=lambda r: (-r[0].day.toordinal(), r[0].group))
            _, _, v = min(other, key=lambda r: (abs((a.day-r[0].day).days), abs(r[1]-m), r[0].group))
            add("unit-memory", c, tv(p, u), tv(p, v))
    for (loc, year), (miss, known) in by_year.items():
        if miss and known:
            c = next(seq[0] for seq in groups if seq[0].loc == loc and seq[0].day.year == year)
            add("missing-dialect", c, fmean(known), fmean(miss))


def show(key, rows, counts, detail):
    year_values = []
    for year, seq in sorted(groupby(rows, lambda r: r[0].year).items()):
        visits = groupby(seq, lambda r: r[:2]).values()
        a, b = [fmean(fmean(r[i] for r in day) for day in visits) for i in (2, 3)]
        year_values.append((a, b))
        if detail:
            print(key, year, len(seq), len(visits), a, b)
    if not year_values:
        print(key, "Нет сравнений.", "открыта", "Нет совместимых наблюдений.", sep="\t")
        return
    sign = -1 if key in LOSSES else 1
    deltas = [(x-y)*sign for x, y in year_values]
    a, b = map(fmean, zip(*year_values))
    years, wins = len(deltas), sum(d > 0 for d in deltas)
    rng = random.Random(SEED)
    boot = [fmean(rng.choices(deltas, k=years)) for _ in range(1999)]
    q = quantiles(boot, n=40, method="inclusive")
    status = "открыта"
    if years >= 5 and len(rows) >= 20:
        if fmean(deltas) <= 0:
            status = "отклонена"
        elif wins*3 >= 2*years and sum(deltas) > max(deltas) and q[0] > 0:
            status = "кандидат"
    extra = ""
    if key == "long-dialect":
        extra = f" Slow {counts['slow']}, fast {counts['fast']}."
        if status == "кандидат" and min(counts["slow"], counts["fast"]) < 5:
            status = "открыта"
    print(key, f"Сравнений {len(rows)}, лет {years}. A {a:.6f}, B {b:.6f}.", status,
          f"Выигрыш {fmean(deltas):+.6f}, 95% [{q[0]:+.6f}, {q[-1]:+.6f}], лет с выигрышем {wins}/{years}.{extra}",
          sep="\t")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--detail", action="store_true")
    args = p.parse_args()
    rows = read(args.directory/FILE)
    output = defaultdict(list)

    def add(key, c, a, b):
        output[key].append((c.day, c.loc, a, b))

    fours = [c for c in rows if len(c.gaps) == 3]
    groups = list(groupby(rows, lambda c: (c.day, c.loc, c.group)).values())
    flags(fours, add)
    library(fours, add)
    counts = dialect(rows, add)
    files(groups, add)
    units(groups, add)
    for key in KEYS:
        show(key, output[key], counts, args.detail)


if __name__ == "__main__":
    main()
