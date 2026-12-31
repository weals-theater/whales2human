"""Verify the additional T-5220 sample ranges. No network access."""
import argparse
import csv
from hashlib import sha256
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PINS = {
    "isolation-plan.md": "f40177b5fcc029f04ac77ca2461feec268d11ff4587ba01cc90590b53b2ec254",
    "remaining.py": "9eb2ebddf172d9062868cdb8b6f8428ed11d1df89ed3df5b91a0f01af09152d3",
    "remaining.csv": "335edcf0cecbc9e7d0a6d994e5dec7cea6acc7b35ae6ed9ac8968e0c2eeac11c"
}


def verify(first, older, raw=False):
    if not __debug__:
        raise SystemExit("Run without Python optimization")
    ns = runpy.run_path(str(HERE / "check_ranges.py"))
    for name, expected in {**ns["PINS"], **PINS}.items():
        assert sha256((HERE / name).read_bytes()).hexdigest() == expected, name
    with (HERE / "remaining.csv").open(encoding="ascii", newline="") as stream:
        pins = list(csv.DictReader(stream))
    assert len(pins) == 16
    rows = runpy.run_path(str(HERE / "remaining.py"))["rows"]
    caches = {}
    for panel, root in (("first", first), ("older", older)):
        choices = rows(panel)
        parts = [p for p in pins if p["panel"] == panel]
        assert [r["encounter"] for r in choices] == [int(p["id"]) for p in parts]
        checked = [ns["check_clip"](root, r, p, raw) for r, p in zip(choices, parts)]
        frames = sum(r["samples"] for r in checked) // ns["BLOCK"]
        size = sum(int(p["byte_stop"])-int(p["byte_start"]) for p in parts)
        print(panel, len(checked), "intervals,", frames, "frames,", size, "archive bytes")
        caches[panel] = (root, checked)
    return caches


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("first", type=Path)
    parser.add_argument("older", type=Path)
    parser.add_argument("--raw", action="store_true")
    args = parser.parse_args()
    verify(args.first, args.older, args.raw)
