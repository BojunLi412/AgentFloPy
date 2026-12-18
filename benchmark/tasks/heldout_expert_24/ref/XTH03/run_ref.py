"""Run the XTH03 reference in a child process (libmf6 may abort at interpreter exit) and write answer.json."""
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

out = HERE / "ws_result.json"
subprocess.run([sys.executable, str(HERE / "run_one.py"), str(HERE / "ws"), "{}", str(out)], check=False)
r = json.loads(out.read_text())
ans = {k: round(r[k], 4) for k in M.KEYS}
(HERE / "answer.json").write_text(json.dumps(ans, indent=2) + "\n")
print(json.dumps(ans, indent=2))
