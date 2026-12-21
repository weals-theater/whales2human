"""Candidate denominators only. No forecasts, target summaries or model fits."""
from collections import Counter, defaultdict
from datetime import date
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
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


def support(key, days):
    print(key, "units dates", len(days), len(set(days)))


def pacific(s02, s03):
    pac = read(s02, True)
    gal = read(s03, False)
    for key, rows in [("S02", pac), ("S03", gal)]:
        for name, n in [("outsideband", 4), ("zigzag", 6), ("trimstart", 4), ("tailclock", 3)]:
            support(name+" "+key, [d for d, k, r in rows if k >= n])
    cells = defaultdict(list)
    archives = defaultdict(Counter)
    for d, n, r in pac:
        a, c, label = r["loc"], r["clan_name"], r["coda_type"]
        if n < 4 or c in ("", "#N/A") or not a:
            continue
        cells[a, c, d.year].append((d, label))
        if label not in ("", "#N/A"):
            archives[a, c, label, int(r["nclicks"])][d] += 1
    cells = {k: v for k, v in cells.items() if len(v) >= 20}
    counts = {k: Counter(t for d, t in v) for k, v in cells.items()}
    matched = []
    donors = set()
    for (a, c, y), rows in cells.items():
        if not any(b == a and z != c and t < y for b, z, t in cells):
            continue
        for label in set(t for d, t in rows)-{"", "#N/A"}:
            eligible = {(b, z, t) for (b, z, t), n in counts.items() if b != a and t < y
                        and n.total()-n[label]-n["#N/A"]-n[""] >= 20}
            valid = [(b, t) for b, z, t in eligible if z == c and any(
                h == b and v != c and w == t for h, v, w in eligible)]
            if valid:
                matched.extend(d for d, q in rows if q == label)
                donors.update(valid)
    support("typeban", matched)
    print("typeban donor area-years", len(donors))
    triplets = []
    for dates in archives.values():
        pool = [d for d, n in dates.items() if n >= 2]
        for d in pool:
            if any(b < d and b.year == d.year for b in pool) and any(b.year < d.year for b in pool):
                triplets.append(d)
    support("nearvisit", triplets)
    for train in (True, False):
        support("scalefree "+("train" if train else "test"),
                [d for d, n, r in pac if n == 4 and int(r["nclicks"]) == 5
                 and r["coda_type"] not in ("", "#N/A") and (d.year < 2000) == train])
    cut = sorted({d for d, _, _ in gal})[12]
    for train in (True, False):
        part = [(d, n, r) for d, n, r in gal if (d < cut) == train]
        for name in ["dayvoice", "bridgesound", "codesettle"]:
            valid = []
            for d, n, r in part:
                m = {"dayvoice": 1, "bridgesound": 5, "codesettle": 3}[name]
                word = r["autovpkcodastr"][:m]
                if len(word) == m and set(word) <= set("ai") and (name != "codesettle" or n >= 4):
                    valid.append(d)
            if name == "dayvoice":
                valid = [d for d, n in Counter(valid).items() if n >= 20]
            support(name+" "+("train" if train else "test"), valid)


def mauritius(pdf, script):
    require(script, "1ac1a5b477c97d7b55a632552b7ba6fb1fd7c7594435d05fbf26f64582d459c5")
    require(pdf, "7488d49345b84da6364e8e38933ccd4db3ac206b452c4ff6d4b494ed068e38aa")
    spec = spec_from_file_location("sparring_level", script)
    source = module_from_spec(spec)
    spec.loader.exec_module(source)
    for scene, panels in sorted(source.read(pdf, False).items()):
        _, _, (x0, start), (x1, end), _ = source.PLOTS[scene]
        dt = (end-start)/(x1-x0)
        tracks = {k: (start+(x-x0)*dt, level) for k, (x, level) in panels.items()}
        blocks = sum(all(np.count_nonzero((x >= t) & (x < t+1)) >= 2 for x, _ in tracks.values())
                     for t in range(start, end))
        print("weave", scene, "one-second blocks", blocks)
        for name, (b, _) in tracks.items():
            a, level = next(track for k, track in tracks.items() if k != name)
            n = Counter()
            for j in range(3, len(b)):
                if b[j] < start or b[j] >= end:
                    continue
                i = np.searchsorted(a, b[j]-.1, side="right")-1
                if i < 3 or a[i] < b[j]-.6:
                    continue
                own = np.diff(b[j-3:j+1])
                previous = np.diff(a[i-3:i+1])
                if any(min(q) < .05 or max(q) > .60 for q in (own, previous)):
                    continue
                if j+3 < len(b) and b[j+3] <= end:
                    n["partnerspread"] += 1
                if i >= 5 and j+1 < len(b) and b[j+1] <= end and np.isfinite(level[i-5:i+1]).all():
                    n["loudgap"] += 1
                    n["rising"] += int(source.change(level, i) >= 1)
            print("anchor", scene, name, dict(n))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("s02", "s03", "pdf", "script"):
        p.add_argument(key, type=Path)
    args = p.parse_args()
    pacific(args.s02, args.s03)
    mauritius(args.pdf, args.script)
