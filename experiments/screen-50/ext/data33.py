"""Common pinned inputs and historical decisions for local screens."""
from pathlib import Path
import contextlib
import io
import runpy

with contextlib.redirect_stdout(io.StringIO()):
    raw = runpy.run_path(str(Path(__file__).with_name("support.py")))
old, nw, pairs19, groups, swss = [raw[n] for n in ["old", "nw", "pairs19", "groups", "swss"]]
