"""Independent recount of three S782M screening candidates from source rows."""
import csv
from collections import Counter, defaultdict
import hashlib
from itertools import groupby
from math import log
from pathlib import Path
from random import Random
from statistics import mean
import sys


def split(seq, key):
    return {k: list(v) for k, v in groupby(sorted(seq, key=key), key)}


def centre(rows):
    def midpoint(v):
        a = sorted(v)
        return log(a[(len(a)-1)//2] * a[len(a)//2])/2
    return [midpoint(col) for col in zip(*(r["v"] for r in rows))]


def fit(r, library):
    def distance(k):
        return sum((log(x)-m)**2 for x, m in zip(r["v"], library[k]))
    return int(min(sorted(library), key=distance) == r["codatype"])


def report(values):
    for name, seen in values.items():
        by_year = defaultdict(list)
        for (when, place), pairs in seen.items():
            by_year[when[-4:]].append(list(map(mean, zip(*pairs))))
        years = [list(map(mean, zip(*v))) for v in by_year.values()]
        print(name, sum(map(len, seen.values())), len(years), *[f"{mean(c):.6f}" for c in zip(*years)])


def main():
    source = Path(sys.argv[1])/"data_MedSpermWhales_AnalysedCodas.csv"
    assert hashlib.sha256(source.read_bytes()).hexdigest() == (
        "67148f6eed6d8373755eabe9409941e4fc033d34c365949d3a77897f5ebe2d71")
    values = defaultdict(lambda: defaultdict(list))
    rows = []
    with source.open(newline="") as data:
        for r in csv.DictReader(data):
            r["v"] = [float(r[f"ICI{k}"]) for k in range(1, int(r["nclicks"]))]
            if min(r["v"]) > 0:
                rows.append(r)
    fours = [r for r in rows if len(r["v"]) == 3]
    for day, seq in split(fours, lambda x: (x["date"], x["loc"])).items():
        library = [r for r in fours if r["loc"] != day[1] and r["year"] != day[0][-4:]]
        pool = split(library, lambda x: x["codatype"])
        clean = {k: [r for r in v if r["codacontam"] == "clean"] for k, v in pool.items()}
        clean = {k: centre(v) for k, v in clean.items() if len(v) >= 5}
        full = {k: centre(pool[k]) for k in clean}
        for k, v in split(seq, lambda x: x["codatype"]).items():
            if k not in clean or len(clean) < 2:
                continue
            check = defaultdict(list)
            for r in v:
                a, b = fit(r, clean), fit(r, full)
                check[float(r["codamax"]) >= .90].append(a)
                values["trim-library"][day].append((a, b))
            if len(check) == 2:
                values["posterior-check"][day].append((mean(check[True]), mean(check[False])))

    # Same sequence of permutations, different calculation (one minus overlap).
    rng = Random(36782)
    block = defaultdict(list)
    for r in rows:
        block[r["date"], r["loc"], r["grpvar"]].append(r)
    for (when, place, _), seq in block.items():
        labels = [r["codatype"] for r in seq]
        counts = Counter(labels)
        for name in dict.fromkeys(r["file"] for r in seq):
            sub = [r["codatype"] for r in seq if r["file"] == name]
            n, m = len(sub), len(seq)-len(sub)
            if n < 3 or m < 5:
                continue
            def difference(v):
                return 1 - sum(min(u/n, (counts[k]-u)/m) for k, u in Counter(v).items())
            sample, other = list(labels), []
            for _ in range(199):
                rng.shuffle(sample)
                other.append(difference(sample[:n]))
            values["file-split"][when, place].append((difference(sub), mean(other)))
    report(values)


if __name__ == "__main__":
    main()
