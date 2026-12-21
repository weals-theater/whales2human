"""Retrospective fork-only review check for #539. See companion-blocks-plan.md."""

import argparse
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
from statistics import mean

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import companion_links as h


@dataclass
class Block:
    tag: str
    rec: str
    state: str
    time: float
    members: list
    yes: int
    n: int

    @property
    def rate(self):
        return self.yes / self.n


def group(blocks, key):
    out = defaultdict(list)
    for b in blocks:
        out[getattr(b, key)].append(b)
    return out


def anchors(best, traces, details):
    found = {}
    for line, (w, o) in sorted(best.items()):
        st = h.state(traces, w["tag"], w["t"])
        b = found.setdefault(
            w["row"], Block(w["tag"], w["rec"], st, w["t"], [w["row"]], 0, 0)
        )
        b.yes += h.regular(o)
        b.n += 1
        if details:
            print("assignment", line, w["row"], w["t"], st, int(h.regular(o)))
    return sorted(found.values(), key=lambda x: (x.tag, x.rec, x.time, x.members))


def runs(blocks, gap):
    # time is the final represented anchor of the current run.
    out = []
    for b in blocks:
        if (
            not out
            or b.rec != out[-1].rec
            or b.state != out[-1].state
            or b.time - out[-1].time > gap
        ):
            out.append(Block(b.tag, b.rec, b.state, b.time, [], 0, 0))
        z = out[-1]
        z.n += b.n
        z.yes += b.yes
        z.members.extend(b.members)
        z.time = b.time
    return out


def counts(blocks, label):
    for st, bs in sorted(group(blocks, "state").items()):
        largest = max(bs, key=lambda b: b.n)
        print(
            label,
            st,
            "regular calls anchors blocks recs max first-anchor",
            sum(b.yes for b in bs),
            sum(b.n for b in bs),
            sum(len(b.members) for b in bs),
            len(bs),
            len({b.rec for b in bs}),
            largest.n,
            largest.members[0],
        )


def diff(bs, weighted=False):
    cells = group(bs, "state")

    def value(g):
        if weighted:
            return sum(b.yes for b in g) / sum(b.n for b in g)
        return mean(b.rate for b in g)

    return value(cells["D"]) - value(cells["L"])


def describe(bs, traces, details):
    by_day = defaultdict(list)
    for tag, g in sorted(group(bs, "tag").items()):
        by_day[traces[tag][0]].append(diff(g))
        if details:
            print("tag", tag, len(g), diff(g))
    day = [mean(g) for g in by_day.values()]
    loo = [mean(day[:i] + day[i + 1 :]) for i in range(len(day))]
    signs = sum(
        abs(sum(s * x for s, x in zip(combo, day, strict=True)))
        >= abs(sum(day)) - 1e-12
        for combo in product((-1, 1), repeat=len(day))
    )
    mixed = [diff(g) for g in group(bs, "rec").values() if len(group(g, "state")) == 2]
    print(
        "block-weight tag, date, omit range, date signs",
        mean(x for values in by_day.values() for x in values),
        mean(day),
        min(loo),
        max(loo),
        signs,
        2 ** len(day),
    )
    print("mixed REC mean", len(mixed), mean(mixed) if mixed else "NA")


def permute(bs, key):
    # The same eight eligible tags throughout. Permute D/L within REC or tag.
    # Fixed block counts in each state keep both denominators positive.
    by_tag = group(bs, "tag")
    cells = []
    for tag, g in sorted(by_tag.items()):
        for label, grp in sorted(group(g, key).items()):
            cells.append((tag, grp, sum(b.state == "D" for b in grp)))
    size = prod(comb(len(g), k) for _, g, k in cells)
    exact = size <= 100000
    n = size if exact else 19999
    rng = np.random.default_rng(539)
    values = np.zeros((n, 2))
    totals = Counter()
    # Mixed-radix enumeration. Otherwise sample uniform fixed-size subsets.
    stride = 1
    for tag, g in sorted(by_tag.items()):
        observed = np.array([[b.n, b.yes, 1, b.rate] for b in g]).sum(axis=0)
        desc = np.zeros((n, 4))
        for t, grp, k in cells:
            if t != tag or not k:
                continue
            x = np.array([[b.n, b.yes, 1, b.rate] for b in grp])
            if k == len(grp):
                desc += x.sum(axis=0)
                continue
            totals["moving"] += len(grp)
            totals["mixed"] += 1
            if exact:
                opts = np.array(
                    [
                        x[list(idx)].sum(axis=0)
                        for idx in combinations(range(len(grp)), k)
                    ]
                )
                desc += opts[np.arange(n) // stride % len(opts)]
                stride *= len(opts)
            else:
                order = rng.random((n, len(grp))).argsort(axis=1)
                desc += x[order[:, :k]].sum(axis=1)
        left = observed - desc
        values += desc[:, 1::2] / desc[:, ::2] - left[:, 1::2] / left[:, ::2]
    assert (not exact or stride == n) and np.isfinite(values).all()
    values /= len(by_tag)
    print(
        "shuffle",
        key,
        "movable blocks groups assignments draws",
        totals["moving"],
        totals["mixed"],
        size,
        n,
    )
    for j, label in enumerate(("call", "block")):
        obs = mean(diff(g, j == 0) for g in by_tag.values())
        score = values[:, j]
        hits = int(sum(score >= obs - 1e-12))
        print(
            label,
            "obs null-mean min max hits upper",
            obs,
            score.mean(),
            score.min(),
            score.max(),
            hits,
            (hits + int(not exact)) / (n + int(not exact)),
        )


def main(root, details):
    rows, traces = h.pr.read(root), h.sensors(root)
    for scoped in (False, True):
        print("REC scoped", scoped)
        best = h.h8(h.contexts(rows, traces, scoped), traces)
        data = anchors(best, traces, details)
        for st, bs in group(data, "state").items():
            assert (sum(b.yes for b in bs), sum(b.n for b in bs)) == {
                "D": (142, 338),
                "L": (70, 653),
            }[st]
        tags = [
            tag
            for tag, g in group(data, "tag").items()
            if all(sum(b.n for b in g if b.state == s) >= 3 for s in "DL")
        ]
        assert len(tags) == 8
        assert (
            abs(
                mean(
                    diff(g, True)
                    for tag, g in group(data, "tag").items()
                    if tag in tags
                )
                - 0.411457
            )
            < 5e-7
        )
        for gap in (None, 60, 30, 120):
            print("gap", gap)
            blocks = data if gap is None else runs(data, gap)
            counts(blocks, "all")
            keep = [b for b in blocks if b.tag in tags]
            counts(keep, "eight")
            describe(keep, traces, details)
            if gap in (None, 60):
                permute(keep, "rec")
                permute(keep, "tag")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--details", action="store_true")
    a = p.parse_args()
    main(a.root, a.details)
