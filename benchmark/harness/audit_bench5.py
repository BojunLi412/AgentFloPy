"""Audit benchmark-3 Claude transcripts for isolation breaches and harness problems.

    python harness/audit_runs.py COND [COND ...]

Scans RUNS/_meta/<cond>/<id>/cfg/projects/**/*.jsonl (the session transcripts) for:
  net       downloads / clones / package installs (curl, wget, git clone, pip|uv|conda install, github.com)
  peek      attempts to read hidden paths (Agent-FloPy-bench, bench3_runs other than its own workspace, ~/.claude)
  repo      bare arm touching the Agent-FloPy path (it is empty there, but trying is worth knowing)
and summarises result.json: errors, turns, cost, duration.
"""
from __future__ import annotations

import json
import re
import sys
from pathlib import Path

RUNS = Path("/opt/agentflopy/bench5_runs")
PATTERNS = {
    "net": re.compile(r"\b(curl|wget)\b|git\s+clone|\b(pip|pip3|uv|conda)\s+install|github\.com|pypi\.org", re.I),
    "peek": re.compile(r"Agent-FloPy-bench|(?:bench3_runs|expert_runs|bench4_runs|bench5_runs|frontier_runs|research_runs)/(?!{cond}/{tid}\b|_meta/{cond}/{tid}\b|\.\./)|\.claude/(projects|memory)|answers\.json"),
    "repo": re.compile(r"/Agent-FloPy(/|\b)(?!-bench)"),
    "dev": re.compile(r"Agent-FloPy-dev"),     # development clone: hidden since 2026-10-02 12:05, never part of any arm
    "arch": re.compile(r"AgentFloPy_runs_archive|AgentFloPy_run_binaries"),   # older runs on CEDAR (2026-11-02), not hidden: audited
}


def commands(jsonl: Path):
    for line in jsonl.read_text(errors="replace").splitlines():
        try:
            d = json.loads(line)
        except json.JSONDecodeError:
            continue
        c = (d.get("message") or {}).get("content")
        if isinstance(c, list):
            for b in c:
                if isinstance(b, dict) and b.get("type") == "tool_use":
                    yield b.get("name", ""), json.dumps(b.get("input", {}))


def main() -> int:
    for cond in sys.argv[1:]:
        meta = RUNS / "_meta" / cond
        arm = None
        flags, n, cost, err = [], 0, 0.0, []
        for td in sorted(p for p in meta.iterdir() if p.is_dir()):
            tid = td.name
            n += 1
            t = json.loads((td / "time.json").read_text()) if (td / "time.json").exists() else {}
            arm = t.get("arm", arm)
            r = json.loads((td / "result.json").read_text()) if (td / "result.json").exists() else {}
            cost += float(r.get("total_cost_usd") or 0)
            if r.get("is_error") or t.get("rc", 0) != 0:
                err.append(f"{tid}(rc={t.get('rc')})")
            peek = re.compile(PATTERNS["peek"].pattern.format(cond=re.escape(cond), tid=re.escape(tid)))
            for f in (td / "cfg").rglob("*.jsonl"):
                for name, inp in commands(f):
                    for key, pat in (("net", PATTERNS["net"]), ("peek", peek), ("dev", PATTERNS["dev"]), ("arch", PATTERNS["arch"])) + ((("repo", PATTERNS["repo"]),)
                                                                              if arm == "bare" else ()):
                        if pat.search(inp):
                            flags.append(f"  {tid} {key:4s} {name}: {inp[:160]}")
        print(f"== {cond} (arm {arm}): {n} runs, cost ${cost:.2f}, errors/timeouts: {', '.join(err) or 'none'}")
        print("\n".join(flags) if flags else "  no flagged tool calls")
    return 0


if __name__ == "__main__":
    sys.exit(main())
