"""Post hoc T-5220 disjoint probes using the primary implementation."""
from decimal import Decimal as D
from math import ceil, fsum
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
peak = runpy.run_path(str(HERE / "peak.py"))
score, FS = peak["base"], peak["FS"]
names = ("fitted", "shift35", "later", "mirror")


def gap(info, key, time):
    return D(str(getattr(info, "y"+key))) + D(str(getattr(info, "v"+key))) * (
        D(time) - D(str(getattr(info, key))))


def one(root, row):
    info, x = score["load"](root, row)
    y, level, pos, t = score["locate"](x, info)
    del x
    spec = peak["narrow"](y, pos)
    mid = (info.start+info.end)/2
    d = 60 + ceil(max(gap(info, "b", k)-gap(info, "a", k)
                      for k in (info.start, info.end)))
    # Check separation on the actual filtered signal, including
    # the energy sum at the outermost samples of the side probes.
    def delay(key):
        return float(getattr(info, "y"+key)) + (t-int(getattr(info, key)))*float(getattr(info, "v"+key))
    a, b = delay("a"), delay("b")
    first = np.rint(pos+(a-23)*FS/1000).astype(int)-19
    last = np.rint(pos+(b+23)*FS/1000).astype(int)+20
    late = np.rint(pos+(a+d-23)*FS/1000).astype(int)-19
    early = np.rint(pos+(-a+23)*FS/1000).astype(int)+20
    assert np.all(b>a) and np.all((early<pos-197) & (pos+197<first) & (last<late))
    out = []
    for offset, sign in ((0,1),(35,1),(d,1),(0,-1)):
        bits = score["mark"](level, pos, t, info, offset=offset, sign=sign)
        left, right = [score["matches"](bits, t, level[pos], use, 6)
                       for use in (t <= mid-1, t >= mid+1)]
        out.append(score["vote"](spec, left, right))
    print(info.encounter, d, *(peak["fmt"](s) for s in out))
    return out


def report(title, results):
    print(title, "paired n fitted control difference omit_min omit_max")
    for common in (False, True):
        for j in (1,2,3):
            rows = [r for r in results if r[0] is not None and r[j] is not None
                    and (not common or None not in r)]
            x = [float(r[0]-r[j]) for r in rows]
            n = len(rows)
            if n < 2:
                print("all4" if common else "pair", names[j], n, "insufficient")
                continue
            loo = [(fsum(x)-v)/(n-1) for v in x]
            print("all4" if common else "pair", names[j], n, *(peak["fmt"](v) for v in (
                fsum(r[0] for r in rows)/n, fsum(r[j] for r in rows)/n,
                fsum(x)/n, min(loo), max(loo))))


def main(first, older, low_a, low_b):
    peak["test"]()
    print("id added_ms", *names)
    for title, module, roots in (("original", "check_ranges.py", (first,older)),
                                 ("remaining", "remaining_check.py", (low_a,low_b))):
        records = []
        caches = runpy.run_path(str(HERE / module))["verify"](*roots)
        for panel, (root, rows) in caches.items():
            print(title, panel)
            part = [one(root, row) for row in rows]
            if title == "original":
                report(panel, part)
            records.extend(part)
        if title == "remaining":
            report(title, records)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    main(*map(Path, sys.argv[1:]))
