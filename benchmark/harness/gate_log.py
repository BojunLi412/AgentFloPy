"""Harness-side log of every finish-gate call a session makes through its Stop hook. Not part of any toolkit: the
solver's view of the hook is unchanged (stdin, stdout, stderr and the exit code pass through untouched).

    python gate_log.py LOGDIR CMD...      (written into the Stop hook command by harness/run_claude.py)

Per call, LOGDIR/callNN/ holds call.json (start time, seconds for the snapshot and for the gate, exit code, the hook
input), stdout.txt, stderr.txt, and ws/: a snapshot of the workspace taken BEFORE the gate runs: model input files,
scripts, answer.json, the statement files and trace.json (MF6 binary output, listing files, the task's inputs/ copy
and files over 20 MB are left out; at most 300 MB). Comparing the snapshots of successive calls shows whether the
solver changed its model or its answers after a block.
"""
import json
import shutil
import subprocess
import sys
import time
from pathlib import Path

SKIP = {".hds", ".cbc", ".ucn", ".bud", ".trk", ".bin", ".grb", ".lst", ".pyc"}
MAX_FILE = 20e6
MAX_TOTAL = 300e6


def snapshot(ws: Path, dst: Path) -> dict:
    n = total = skipped = 0
    for f in sorted(ws.rglob("*")):
        if not f.is_file() or f.is_symlink():
            continue
        rel = f.relative_to(ws)
        size = f.stat().st_size
        if rel.parts[0] == "inputs" or f.suffix.lower() in SKIP or size > MAX_FILE or total + size > MAX_TOTAL:
            skipped += 1
            continue
        (dst / rel).parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(f, dst / rel)
        n += 1
        total += size
    return {"files": n, "bytes": total, "skipped": skipped}


def main() -> int:
    log, cmd = Path(sys.argv[1]), sys.argv[2:]
    data = sys.stdin.read()
    try:
        ws = Path(json.loads(data).get("cwd") or ".")
    except (ValueError, AttributeError):
        ws = Path.cwd()
    if "--ws" in cmd[:-1]:          # the workspace the gate checks (the hook's cwd is the shell's current folder)
        ws = Path(cmd[cmd.index("--ws") + 1])
    rec = {"start": time.time(), "cwd": str(ws), "hook_input": data[:4000]}
    d = None
    try:
        log.mkdir(parents=True, exist_ok=True)
        n = 1 + sum(1 for p in log.glob("call*") if p.is_dir())
        d = log / f"call{n:02d}"
        d.mkdir()
        rec["snapshot"] = snapshot(ws, d / "ws")
    except Exception as e:          # the log must never stop the gate from running
        rec["snapshot_error"] = repr(e)
    rec["snapshot_s"] = time.time() - rec["start"]
    if d:
        (d / "call.json").write_text(json.dumps(rec, indent=1))
    t = time.time()
    p = subprocess.run(cmd, input=data, capture_output=True, text=True)
    rec.update(gate_s=time.time() - t, rc=p.returncode)
    if d:
        try:
            (d / "stdout.txt").write_text(p.stdout or "")
            (d / "stderr.txt").write_text(p.stderr or "")
            (d / "call.json").write_text(json.dumps(rec, indent=1))
        except OSError:
            pass
    sys.stdout.write(p.stdout or "")
    sys.stderr.write(p.stderr or "")
    return p.returncode


if __name__ == "__main__":
    sys.exit(main())
