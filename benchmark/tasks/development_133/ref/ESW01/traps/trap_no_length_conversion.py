"""Trap 1: model built in feet without DFW LENGTH_CONVERSION (n treated as ft-based)."""
import json, sys
from pathlib import Path
here = Path(__file__).parent
sys.path.insert(0, str(here.parent))
from model import answer_from, build
ref = json.loads((here.parent / "answer.json").read_text())
a = answer_from(*build(here / "T1_no_length_conversion", length_conversion=None))
out = {k: {"trap": a[k], "ref": ref[k], "rel_shift": (a[k] - ref[k]) / ref[k]} for k in ref}
(here / "T1_no_length_conversion.json").write_text(json.dumps(out, indent=2))
print(json.dumps(out, indent=2))
