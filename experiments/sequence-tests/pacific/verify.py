"""Audit the three S02 candidates independently, including an exact positional null."""

import argparse
import csv
from bisect import bisect_left, bisect_right
from collections import defaultdict
from datetime import date
from decimal import Decimal
from hashlib import sha256
from math import fsum, log
from pathlib import Path
from statistics import fmean, median, quantiles

import numpy as np


def observations(path):
    if sha256(path.read_bytes()).hexdigest() != (
        "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf"
    ):
        raise ValueError("S02 version mismatch")
    groups = defaultdict(list)
    with path.open(encoding="utf-8-sig") as f:
        for r in csv.DictReader(f):
            if r["nclicks"] != "5" or r["clan_name"] == "#N/A" or r["coda_type"] == "#N/A":
                continue
            try:
                day = date.fromisoformat(r["date"])
            except ValueError:
                continue
            g = tuple(Decimal(r[f"ICI{k}"]) for k in range(1, 5))
            if all(t > 0 for t in g):
                groups[day, r["clan_name"], r["grpvar"], r["coda_type"]].append(g)
    return groups


def conditional_null(rows):
    """Sum over all ways for a position j to be second and its neighbour i first."""
    margins = [sorted(column) for column in zip(*rows)]
    n = len(rows)
    count = 0
    for j in range(4):
        for y in margins[j]:
            # Ties beat the runner-up at earlier positions only.
            below = [(bisect_left if k < j else bisect_right)(column, y)
                     for k, column in enumerate(margins)]
            for i in range(4):
                if abs(i - j) == 1:
                    k, h = sorted(set(range(4)) - {i, j})
                    count += (n - below[i]) * below[k] * below[h]
    return count / n**4


def consecutive(g):
    a, b = sorted(range(4), key=lambda k: -g[k])[:2]
    return int(abs(a - b) == 1)


def simulated_null(rows, rng):
    """Rebuild the same draws as screen.py by shuffling indices."""
    n = len(rows)
    columns = tuple(zip(*rows))
    count = 0
    for _ in range(999):
        perm = [rng.permutation(n) for _ in range(4)]
        for i in range(n):
            g = [column[p[i]] for p, column in zip(perm, columns)]
            count += consecutive(g)
    for _ in range(999):
        rng.permutation(n)  # Consume the permutations for question 10.
    return count / (999 * n)


def fit(samples):
    logs = {k: [list(map(log, g)) for g in rows] for k, rows in samples.items()}
    centres = {k: list(map(median, zip(*rows))) for k, rows in logs.items()}
    residual = np.array([[a - b for a, b in zip(item, centres[k])]
                         for k, rows in logs.items() for item in rows])
    moments = np.array([[fmean(a * b) for b in residual.T] for a in residual.T])
    # Whiten by triangular solve, independently of inverse-distance code.
    lower = np.linalg.cholesky(np.where(np.eye(4), moments, .8 * moments))
    duration = {k: [log(sum(g)) for g in rows] for k, rows in samples.items()}
    typical = {k: median(values) for k, values in duration.items()}
    res = {k: [x - typical[k] for x in values] for k, values in duration.items()}
    q90 = {k: quantiles(v, n=10, method="inclusive")[8] for k, v in res.items()}
    pooled = quantiles([r for v in res.values() for r in v], n=10, method="inclusive")[8]

    def compare(k, g):
        x = list(map(log, g))
        differences = np.array([np.subtract(x, centres[t]) for t in sorted(centres)]).T
        transformed = np.linalg.solve(lower, differences)
        scaled = differences / np.sqrt(moments.diagonal())[:, None]
        recovered = tuple(sorted(centres)[np.linalg.norm(d, axis=0).argmin()] == k
                          for d in (transformed, scaled))
        value = log(sum(g)) - typical[k]
        losses = tuple(abs(value - q) * (.9 if value >= q else .1) for q in (q90[k], pooled))
        return recovered, losses

    return compare


def check(groups):
    scores = defaultdict(lambda: defaultdict(list))
    rng = np.random.default_rng(3702)
    for y in sorted({day.year for day, *_ in groups}):
        training, coverage = defaultdict(list), defaultdict(set)
        for (day, _, _, k), rows in groups.items():
            if day.year != y:
                training[k].extend(rows)
                coverage[k].add(day.year)
        kept = {k: v for k, v in training.items() if len(v) >= 20 and len(coverage[k]) >= 3}
        if len(kept) < 2:
            continue
        compare = fit(kept)
        for key in sorted(groups):
            day, clan, _, k = key
            if day.year != y or k not in kept:
                continue
            rows = groups[key]
            unit = day, clan
            for g in rows:
                acc, loss = compare(k, g)
                scores["gap-covariance"][unit].append(acc)
                scores["duration-tail"][unit].append(loss)
            if len(rows) >= 5:
                null, exact = simulated_null(rows, rng), conditional_null(rows)
                for g in rows:
                    obs = consecutive(g)
                    scores["peak-runner"][unit].append((obs, null))
                    scores["peak-exact"][unit].append((obs, exact))
    return scores


def summarize(key, data, reference):
    by_year = defaultdict(list)
    for (day, clan), pairs in data.items():
        by_year[day.year].append(tuple(map(fmean, zip(*pairs))))
    rows = [tuple(map(fmean, zip(*by_year[y]))) for y in sorted(by_year)]
    factor = -1 if key == "duration-tail" else 1
    diff = [factor * (a - b) for a, b in rows]
    a, b = map(fmean, zip(*rows))
    n = sum(map(len, data.values()))
    text = f"Сравнений {n}, лет {len(diff)}. A {a:.6f}, B {b:.6f}."
    print(key, text, f"Date-clan units {len(data)}, minimum omit-year gain "
          f"{(fsum(diff) - max(diff)) / (len(diff) - 1):.6f}")
    if key in reference and (text != reference[key][1] or reference[key][2] != "кандидат"):
        raise AssertionError("Mismatch for " + key)
    # Supplemental sensitivity to the smallest years, independent of screening.
    dense = [d for y, d in zip(sorted(by_year), diff) if len(by_year[y]) >= 5]
    print("  At least five date-clan units:", len(dense), "years, gain", f"{fmean(dense):.6f}",
          "wins", sum(x > 0 for x in dense))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    with Path(__file__).with_name("results.tsv").open(encoding="utf-8") as f:
        reported = {r[0]: r for r in csv.reader(f, delimiter="\t")}
    cells = observations(args.directory / "pacific_coda_data.csv")
    print("Eligible calls before year-specific support", sum(len(c) for c in cells.values()))
    for key, data in check(cells).items():
        summarize(key, data, reported)
