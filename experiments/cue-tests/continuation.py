"""Input checks and pre-sixth-click contrasts for questions 26 to 50."""
import csv
from datetime import datetime
from hashlib import sha256
from itertools import accumulate
from math import isfinite, log
from pathlib import Path
from statistics import fmean, median

SOURCES = {
    "S01": ("DominicaCodas.csv", "%d/%m/%Y",
            "53dd44fbfb0040da93656aa44883954f3abe18dd6539e90c625af86a96db6b45"),
    "S02": ("S02/pacific_coda_data.csv", "%Y-%m-%d",
            "96bbf264286eadc94c3d2d68229b133fa135733f759c0bad915c66ccd7a84acf"),
    "S03": ("S03/codasp.galapagos.20260423.csv", "%Y%m%d",
            "7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d"),
}


def inputs(root, domain):
    name, fmt, digest = SOURCES[domain]
    path = Path(root) / name
    if sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Check {domain} source version")
    with path.open(encoding="utf-8-sig", newline="") as stream:
        for row in csv.DictReader(stream):
            try:
                date = row["Date" if domain == "S01" else "date"]
                if domain == "S01":
                    date = date.replace("-", "/")
                day = datetime.strptime(date.strip(), fmt).date().isoformat()
                labels = ""
                if domain == "S03":
                    labels = row["autovpkcodastr"].strip()
                    if len(labels) < 6 or set(labels) - set("ai"):
                        continue
                    fields = [row[f"ICI{j}"].strip() for j in range(1, 26)]
                    n = len(labels)-1
                    if n > len(fields) or any(fields[n:]):
                        continue
                    gaps = [float(s) for s in fields[:n]]
                else:
                    if int(row["nClicks" if domain == "S01" else "nclicks"]) < 6:
                        continue
                    gaps = [float(row[f"ICI{j}"]) for j in range(1, 6)]
            except (TypeError, ValueError):
                continue
            if all(x > 0 and isfinite(x) for x in gaps):
                yield day, gaps[:5], labels[:6]


def islands(gaps, logs, labels):
    p = labels[:5]
    sixth = labels[5]
    switched = [x != y for x, y in zip(p, p[1:])]
    changes = [j for j in range(4) if switched[j]]
    repeats = [j for j in range(4) if not switched[j]]
    total = sum(gaps[:4])
    center = log(median(gaps[:4]))
    changed = p[-1] != sixth
    yield "island-splice", switched[max(range(4), key=gaps.__getitem__)], changed
    yield "short-stitch", not switched[min(range(4), key=gaps.__getitem__)], not changed
    if len(set(p)) == 2:
        rare = min("ai", key=p.count)
        arrivals = [logs[j] for j in range(4) if p[j+1] == rare]
        if arrivals:
            yield "minority-call", fmean(arrivals), sixth == rare
    yield "bridge-weight", sum(gaps[j] for j in changes)/total, p[0] == sixth
    yield "start-memory", sum(gaps[j] for j in range(4) if p[j] == "a")/total, sixth == "a"
    if changes and repeats:
        diff = fmean(logs[j] for j in changes) - fmean(logs[j] for j in repeats)
        yield "suffix-strain", abs(diff), changed
        yield "seam-dilation", diff, logs[4]-center
    if "a" in p:
        times = accumulate(gaps[:4], initial=0.)
        centroid = fmean(t/total for t, label in zip(times, p) if label == "a")
        yield "late-balance", centroid, log((gaps[3]+gaps[4])/(gaps[0]+gaps[1]))
    yield "seam-reset", switched[0] and switched[3], -abs(logs[4]-logs[0])
    yield "switch-return", p[2] == p[4] != p[3], -abs(logs[4]-logs[3])
    if len(set(p[:4])) == 2:
        a, i = [fmean(logs[j] for j in range(4) if p[j] == letter) for letter in "ai"]
        growth = (max(logs)-min(logs)) - (max(logs[:4])-min(logs[:4]))
        yield "two-clocks", abs(a-i), growth
    if changes:
        turn = (logs[3]-logs[2])*(logs[4]-logs[3]) < 0
        yield "seam-rebound", center-logs[changes[-1]], turn


def crossing(gaps, logs):
    a, b, c, d, e = logs
    x, y, z = b-a, c-b, d-c
    _, lo, hi, _ = sorted(logs[:4])
    yield "three-step-wave", -abs(d-a), -abs(e-b)
    yield "even-relay", d-b, e > max(a, c)
    yield "paired-islands", -(abs(x)+abs(z))/2, abs(e-d)
    yield "rank-hollow", min(a,d)-max(b,c), -abs(e-(b+c)/2)
    yield "ramp-catch", min(-x,-y,-z), e > max(a,b,c,d)
    u, v, w, p, q = gaps
    yield "rhythm-debt", (v-u)+(p-w), w-q
    yield "hinge-repeat", abs(d-a), y*(e-d) > 0
    yield "turn-back-cost", int(x*y<0)+int(y*z<0), abs(e-(2*d-c))
    yield "anchor-distance", abs(b-median((a,c,d))), abs(e-d)-abs(e-(lo+hi)/2)
    yield "closing-rank", -abs(d-median((a,b,c))), lo <= e <= hi
    yield "pivot-recurrence", abs(y-x), abs((e-d)-z)
    yield "scale-overlap", -abs(d-a), -abs(abs(x)-abs(e-d))
    yield "horizon-step", max(b,c)-max(a,d), abs(e-(c+d)/2)-abs(e-(a+b)/2)


def cases(root, group):
    domains = {"islands": ("S03",), "crossing": ("S01", "S02")}[group]
    for domain in domains:
        for day, gaps, labels in inputs(root, domain):
            logs = list(map(log, gaps))
            base = logs[:4] + [log(sum(gaps[:4]))]
            if group == "islands":
                base.extend(float(x == "a") for x in labels[:5])
                trials = islands(gaps, logs, labels)
            else:
                trials = crossing(gaps, logs)
            for key, cue, target in trials:
                if all(x is not None and isfinite(x) for x in (*base, cue, target)):
                    yield domain, day, key, base.copy(), float(cue), target
