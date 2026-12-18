"""Time reminder for a Claude Code session (v2.7, skill gap G3): once the session has run --minutes (default 75)
without WS/answer.json, the next tool call returns one message to the model: "write your current best answer.json
now". Step 2b: five runs (HPK02, HSP07, MFL07) were killed at the 2-h limit with in-tolerance results logged but no
answer.json. Printed once per session; never blocks a tool (exit 0), never fails the session (any error: silent).

Hook (PostToolUse, every tool; the harness adds it to the run's .claude/settings.json):

    {"hooks": {"PostToolUse": [{"matcher": "*", "hooks": [{"type": "command", "timeout": 10,
        "command": "PYTHONNOUSERSITE=1 /path/to/python /path/to/Agent-FloPy/skills_v2/tools/time_reminder.py --ws WS --minutes 75"}]}]}}

Input: the hook JSON on stdin (session_id, transcript_path, cwd, tool_name, ...). WS: --ws, else the hook's cwd.
The session start is the first timestamp of the transcript (else the first call of this hook, kept in
WS/.time_reminder.json with the reminded flag). Output when due: {"hookSpecificOutput": {"hookEventName":
"PostToolUse", "additionalContext": "<message>"}} on stdout (Claude Code adds it to the model's context).

    python skills_v2/tools/time_reminder.py --ws WS [--minutes 75] [--now EPOCH]    (manual test: no stdin needed)
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime
from pathlib import Path

STATE = ".time_reminder.json"
MESSAGE = ("TIME: this session has run {minutes:.0f} min and WS/answer.json does not exist yet. Write your current "
           "best answer.json NOW (answer.py readings + write_answer, from the best run you have), then refine it if "
           "time remains: a session that ends without answer.json scores nothing. Do not start long new runs before "
           "it is written.")


def _start_from_transcript(path) -> float | None:
    try:
        with open(path, errors="replace") as f:
            for line in f:
                try:
                    ts = json.loads(line).get("timestamp")
                except (ValueError, AttributeError):
                    continue
                if ts:
                    return datetime.fromisoformat(str(ts).replace("Z", "+00:00")).timestamp()
    except OSError:
        return None
    return None


def check(ws: Path, minutes: float, hook: dict | None, now: float | None = None) -> str | None:
    """The reminder text when due (and records that it was given), else None."""
    now = time.time() if now is None else now
    sf = ws / STATE
    try:
        st = json.loads(sf.read_text()) if sf.is_file() else {}
    except (OSError, ValueError):
        st = {}
    sid = str((hook or {}).get("session_id") or "manual")
    s = st.get(sid) or {}
    if s.get("reminded"):
        return None
    start = s.get("start")
    if start is None:
        start = _start_from_transcript((hook or {}).get("transcript_path") or "") or now
        s["start"] = start
    due = (now - start) >= minutes * 60.0 and not (ws / "answer.json").exists()
    if due:
        s["reminded"] = now
    st[sid] = s
    try:
        sf.write_text(json.dumps(st))
    except OSError:
        pass
    return MESSAGE.format(minutes=(now - start) / 60.0) if due else None


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--ws", type=Path)
    ap.add_argument("--minutes", type=float, default=75.0)
    ap.add_argument("--now", type=float, help="epoch seconds (tests)")
    a = ap.parse_args(argv)
    hook = None
    try:
        if not sys.stdin.isatty():
            data = sys.stdin.read()
            hook = json.loads(data) if data.strip() else None
    except (OSError, ValueError):
        hook = None
    try:
        ws = (a.ws or Path((hook or {}).get("cwd") or ".")).resolve()
        msg = check(ws, a.minutes, hook, a.now)
    except Exception:  # noqa: BLE001   (a reminder must never disturb the session)
        return 0
    if msg:
        print(json.dumps({"hookSpecificOutput": {"hookEventName": "PostToolUse", "additionalContext": msg}}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
