"""Preview or fetch the remaining groups for the T-5220 timing check."""
import argparse
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
IDS = {"first": [26,49,35,71,55,61,14,5,9], "older": [20,70,66,42,33,73,57]}


def rows(panel):
    src = "candidates.py" if panel == "first" else "older.py"
    ns = runpy.run_path(str(HERE / src))
    choices = {}
    for rank, group, row in ns["all_windows"]():
        choices.setdefault(group, row)
    chosen = list(choices.values())
    assert chosen[:12] == list(ns["selected"]())
    kept = json.loads(json.dumps(chosen[12:], default=str))
    assert [row["encounter"] for row in kept] == IDS[panel]
    return kept


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel", choices=list(IDS))
    parser.add_argument("--fetch", type=Path, metavar="DIRECTORY")
    args = parser.parse_args()
    if not __debug__:
        parser.error("run without optimization")
    take = rows(args.panel)
    if args.fetch:
        if args.fetch.resolve().is_relative_to(Path.cwd().resolve()):
            parser.error("supply a private directory outside the repository")
        args.fetch.mkdir(parents=True, exist_ok=True)
        funcs = runpy.run_path(str(HERE / "fetch.py"))
        budget = funcs["Budget"](args.fetch)
    for row in take:
        if args.fetch:
            meta = funcs["save"](row, args.fetch, budget)
            print(row["encounter"], meta["clip_sha256"], budget.used, flush=True)
        else:
            print(row["encounter"], row["start"], row["end"], row["file"])
