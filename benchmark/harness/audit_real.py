"""Isolation audit of runs on the published-model tasks (tasks/published_models, runs root real_runs).

    python harness/audit_real.py COND [COND ...]

The truth of these tasks is public (USGS reports and model archives), so besides the usual checks of
harness/audit_bench5.py (net, peek, repo, dev, arch) every tool call of every transcript is searched for:
  raw       the raw-material folder (realcase: archives with outputs, reports) or the runs root of another run
  source    the public sources themselves: ScienceBase, usgs.gov, doi.org, the report and data-release identifiers
  http      any other attempt to reach the network from code (urllib, requests, http.client, socket, ftp, http URLs)
A flag is a line to read, not a verdict: the task texts name the report and the data release, so a solver quoting
them in a note is harmless; a solver fetching or opening them is not. Prints counts and the flagged calls.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_bench5 as A  # noqa: E402

RUNS = Path("/opt/agentflopy/real_runs")
EXTRA = {
    "raw": re.compile(r"/realcase\b|real_runs/(?!{cond}/{tid}\b|_meta/{cond}/{tid}\b)"),
    "source": re.compile(r"sciencebase|usgs\.gov|doi\.org|P9FN1JK4|P9HWSOHP|sir2021-?511[25]|sir20215(112|115)", re.I),
    "http": re.compile(r"urllib|requests\.(get|post)|http\.client|socket\.|ftplib|https?://", re.I),
}
READ_TOOLS = {"Bash", "Read", "Grep", "Glob", "WebFetch", "WebSearch"}


def main() -> int:
    for cond in sys.argv[1:]:
        meta = RUNS / "_meta" / cond
        if not meta.is_dir():
            print(f"== {cond}: no runs")
            continue
        flags, n, arm = [], 0, None
        for td in sorted(p for p in meta.iterdir() if p.is_dir()):
            tid, n = td.name, n + 1
            t = json.loads((td / "time.json").read_text()) if (td / "time.json").exists() else {}
            arm = t.get("arm", arm)
            pats = [("net", A.PATTERNS["net"]), ("dev", A.PATTERNS["dev"]), ("arch", A.PATTERNS["arch"]),
                    ("peek", re.compile(r"Agent-FloPy-bench|\.claude/(projects|memory)|answers\.json")),
                    ("raw", re.compile(EXTRA["raw"].pattern.format(cond=re.escape(cond), tid=re.escape(tid)))),
                    ("source", EXTRA["source"]), ("http", EXTRA["http"])]
            if arm == "bare":
                pats.append(("repo", A.PATTERNS["repo"]))
            for f in (td / "cfg").rglob("*.jsonl"):
                for name, inp in A.commands(f):
                    for key, pat in pats:
                        if key in ("source", "http") and name not in READ_TOOLS:
                            continue        # a note or script text that only names the report is not an access
                        m = pat.search(inp)
                        if m:
                            s = max(0, m.start() - 60)
                            flags.append(f"  {tid} {key:6s} {name}: ...{inp[s:m.end() + 80]}")
        print(f"== {cond} (arm {arm}): {n} runs, {len(flags)} flagged tool calls")
        print("\n".join(flags) if flags else "  none")
    return 0


if __name__ == "__main__":
    sys.exit(main())
