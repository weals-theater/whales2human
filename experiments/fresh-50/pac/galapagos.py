"""Date-matched context comparisons for the Galapagos catalogue."""
from scipy.stats import rankdata
from itertools import combinations
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from pathlib import Path
import argparse
import csv
import math

import numpy as np


def require(path, digest):
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(path)


def read(path, pac):
    require(path, "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf" if pac else
            "7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d")
    keys = set()
    calls = []
    with path.open(encoding="utf-8-sig") as f:
        for line, r in enumerate(csv.DictReader(f), 2):
            try:
                d = date.fromisoformat(r["date"])
            except ValueError:
                continue
            key = (d, r["grpvar"], r["coda_number"]) if pac else (d, r["codanum"])
            if key in keys:
                raise ValueError((path.name, line))
            keys.add(key)
            n = min(30, int(r["nclicks"])-1) if pac else 25
            size = 0
            for j in range(1, n+1):
                v = float(r[f"ICI{j}"] or "0")
                if not math.isfinite(v) or v <= 0:
                    break
                size += 1
            calls.append((d, size, r))
    return calls



def photo(links, meta, calls):
    dates = sorted({date.fromisoformat(r[k]) for r in links for k in ("date_a","date_b")})
    n = len(dates)
    labels = [set(meta[d]["unit_labels"].split("|")) for d in dates]
    opening = np.array([np.median([np.log(float(r["ICI2"])/float(r["ICI1"])) for r in calls[d]])
                        for d in dates])
    shared = np.array([[bool(a & b) for a in labels] for b in labels])
    i, j = map(np.asarray, zip(*combinations(range(n), 2)))
    if len(i) != len(links) or sum(shared[i,j]) != sum(int(r["shared_unit"]) for r in links):
        raise ValueError("pair mismatch")
    gap = abs(opening[i]-opening[j])
    delay = np.array([(dates[b]-dates[a]).days for a, b in zip(i, j)])
    rng = np.random.default_rng(34301)
    assigned = np.vstack([np.arange(n), rng.permuted(np.tile(np.arange(n), (9999, 1)), axis=1)])
    common = shared[assigned[:, i], assigned[:, j]]

    def diff(mask):
        a = np.mean(gap[mask & shared[i, j]]) if any(mask & shared[i, j]) else np.nan
        b = np.mean(gap[mask & ~shared[i, j]]) if any(mask & ~shared[i, j]) else np.nan
        return b-a

    result = (~common @ gap)/(~common).sum(axis=1) - (common @ gap)/common.sum(axis=1)
    print("phototrace dates links", n, len(links), "distances shared and other",
          gap[shared[i,j]].mean(), gap[~shared[i,j]].mean(), "gain", result[0],
          "as good of 9999", sum(result[1:] >= result[0]-1e-12))
    print("omit", [float(diff((i != k) & (j != k))) for k in range(n)])
    groups = np.digitize(delay, [15, 46])
    gains = [float(diff(groups == g)) for g in sorted(set(groups))]
    print("calendar", gains, "mean", np.nanmean(gains))


def unitrank(day_rows, meta, weather, threshold=.08, five=False):
    field = "wind_ms" if weather else "photo_n"
    daily = defaultdict(list)
    for d, valid in sorted(day_rows.items()):
        if not meta[d][field]:
            continue
        rows = [r for r in valid if (not five or int(r["nclicks"])==5) and
                (weather or r["coda_type"] not in ("", "#N/A"))]
        n = len(rows)
        if n < (5 if five else 10):
            continue
        if weather:
            v = sum(min(float(r["ICI1"]), float(r["ICI2"])) < threshold for r in rows)/n
        else:
            counts = Counter(r["coda_type"] for r in rows)
            v = 1-sum(k*(k-1) for k in counts.values())/(n*(n-1))
        daily[d.year,meta[d]["clan"]].append((float(meta[d][field]),v))

    matrix, years = [], []
    rng = np.random.default_rng(34302)
    for key, rows in sorted(daily.items()):
        if len(rows) < 3:
            continue
        x,y = np.transpose(rows)
        if not np.ptp(x) or not np.ptp(y):
            continue
        def z(v):
            u = rankdata(v)-(len(v)+1)/2
            return u/np.linalg.norm(u)
        p = rng.permuted(np.tile(z(x),(9999,1)), axis=1)
        matrix.append(np.r_[z(x) @ z(y), (p*z(y)).sum(axis=1)])
        years.append(key[0])
    rho = np.array(matrix).mean(axis=0)
    omit = [np.mean([r[0] for r,t in zip(matrix,years) if t != year]) for year in sorted(set(years))]
    good = ((rho[1:]-rho[0])*(-1 if weather else 1) >= -1e-12)
    print(field,threshold,five,"groups years",len(years),len(set(years)),"rho",rho[0],
          "as good of 9999", sum(good), "omit years", min(omit), max(omit))


def main(s02, context):
    rows = read(s02, True)
    daily = context / "daily.csv"
    pairs = context / "social_pairs.csv"
    require(daily, "012903394c1c295b3ac0057cdbd06cd655aac74b289592f0a533c2d9d0c208b7")
    require(pairs, "29ed7161e8d2d01a5d934029cb82e8e9b14a3945c0af6037ec75ec1d342e3d01")
    with daily.open() as f:
        meta = {date.fromisoformat(x["date"]): x for x in csv.DictReader(f)}
    with pairs.open() as f:
        links = [r for r in csv.DictReader(f) if r["year"] == "1987" and r["clan"] == "REG"
                 and r["shared_unit"] != ""]
    context_days = [(d,n,r) for d,n,r in rows if d in meta and r["loc"] == "GAL" and r["clan_name"] == meta[d]["clan"]]
    if len(context_days) != 10598:
        raise ValueError("context join")
    calls = defaultdict(list)
    for d,n,r in context_days:
        if n >= 2:
            calls[d].append(r)
    photo(links, meta, calls)
    for threshold in (.08,.07,.09):
        unitrank(calls,meta,True,threshold)
    unitrank(calls,meta,True,five=True)
    unitrank(calls,meta,False)
    unitrank(calls,meta,False,five=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("s02",type=Path)
    p.add_argument("context",type=Path)
    args = p.parse_args()
    main(args.s02, args.context)
