"""Exact expectation over every two-disjoint-tens split in S03, no sampling."""
import csv
from collections import defaultdict
from hashlib import sha256
from pathlib import Path
from statistics import fmean
import sys


path = Path(sys.argv[1])
assert sha256(path.read_bytes()).hexdigest() == "7836c5e6c051927f2f4ead31414ad3250603664ceaadcb43edde3c5aa34c638d"
with path.open(encoding="utf-8-sig") as f:
    data = list(csv.reader(f))[1:]
split = sorted({row[12] for row in data})[12]
groups = defaultdict(list)
for row in data:
    if row[1] and row[1][0] in ("a", "i"):
        groups[row[12]].append(int(row[1][0] == "a"))
base = fmean(fmean(v) for d, v in groups.items() if len(v) >= 20 and d < split)
moments = []
for d, items in groups.items():
    if d < split or len(items) < 20:
        continue
    p, n = fmean(items), len(items)
    # Finite population variance of either sample mean, and their covariance.
    moments.append((p, p*(1-p)*(n-10)/(10*(n-1)), -p*(1-p)/(n-1)))
errors = []
for i, (p, v, cov) in enumerate(moments):
    original = (base-p)**2+v
    local = ((base-p)/2)**2+1.25*v-cov
    other = fmean(((base+q)/2-p)**2+v+w/4 for j, (q, w, _) in enumerate(moments) if i != j)
    errors.append((original, local, other))
scores = list(map(fmean, zip(*errors)))
print(len(errors), "dates, exact prior, same and other-day MSE", *scores)
print("relative reduction", 1-scores[1]/scores[0])
