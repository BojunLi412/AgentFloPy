"""Stop-hook client of the ablation arm "bare + finish check" (docs/ABLATION_PLAN.md, arm 3). Not part of any toolkit.

The bare solver's sandbox has no toolkit, so its Stop hook cannot run the finish check itself. This client hands the
hook input to the harness (run_claude.relay(), outside the solver's sandbox), which runs the v2.7.1 finish check in a
sandbox of its own that has the toolkit, and passes back the check's stdout, stderr and exit code unchanged.

    python gate_relay.py --relay DIR --ws WS      (the Stop hook command, copied into the run's config folder)

Protocol: DIR/<id>.req ({"ws", "stdin"}, written atomically) -> DIR/<id>.rep ({"rc", "stdout", "stderr"}). No reply
within --wait seconds: exit 0 with a note on stderr (the stop is not blocked).
"""
import argparse
import json
import os
import sys
import time
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--relay", type=Path, required=True)
    ap.add_argument("--ws", type=Path, required=True)
    ap.add_argument("--wait", type=float, default=880.0)
    a = ap.parse_args()
    data = sys.stdin.read()
    a.relay.mkdir(parents=True, exist_ok=True)
    rid = str(time.time_ns())
    tmp = a.relay / f"{rid}.req.tmp"
    tmp.write_text(json.dumps({"ws": str(a.ws), "stdin": data}))
    os.replace(tmp, a.relay / f"{rid}.req")
    rep = a.relay / f"{rid}.rep"
    t0 = time.time()
    while time.time() - t0 < a.wait:
        if rep.exists():
            r = json.loads(rep.read_text())
            sys.stdout.write(r.get("stdout", ""))
            sys.stderr.write(r.get("stderr", ""))
            return int(r.get("rc", 0))
        time.sleep(0.5)
    print("finish check: no reply from the relay; letting it stop", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
