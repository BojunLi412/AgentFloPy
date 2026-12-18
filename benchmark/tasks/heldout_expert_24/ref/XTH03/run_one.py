"""Run one XTH03 variant in its own process and write the result JSON (exits without library finalizers,
because libmf6 6.8.1 loaded through modflowapi occasionally aborts with 'double free' at interpreter exit)."""
import json
import os
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import model as M  # noqa: E402

ws, variant, out = sys.argv[1], json.loads(sys.argv[2]), sys.argv[3]
r = M.build_run(ws, variant)
Path(out).write_text(json.dumps({k: v for k, v in r.items() if not k.startswith("_")} | {"_pw4": r["_pw4"]}))
sys.stdout.flush()
os._exit(0)
