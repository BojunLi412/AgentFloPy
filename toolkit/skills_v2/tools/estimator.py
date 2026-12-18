"""Independent estimator of the finish check (v2.7): one fresh model call that sees ONLY the request text
(WS/.request.md) and the answer key names, and returns a rough hand estimate per key. No model files, no outputs, no
tools, no file access: a black-box second opinion on the order of magnitude of the answers, which finish_gate.py
compares with answer.json (estimate_check.compare: the band x3, relative_to / abs_tol when the estimator gives them).

The call: Claude Code non-interactively, `claude -p --model M --tools "" --safe-mode --no-session-persistence
--output-format json --system-prompt ...` in an empty temporary folder, the request on stdin. --tools "" leaves no
tool; --safe-mode loads no hooks (the session's own Stop hook would call the finish check again), CLAUDE.md, skills
or plugins; --no-session-persistence writes no transcript into the session's config folder. In the Stop hook it
runs inside the run's sandbox with the session's CLAUDE_CONFIG_DIR (its credentials). The answer is cached in
WS/.finish_gate_estimates.json under a hash of the request text, the keys, the model and the prompt version, so a
repeated gate call does not call again.

Settings (environment or finish_gate.py options):
  FINISH_GATE_ESTIMATOR        on (default) | off | cache (use cached answers only, never call: offline replays)
  FINISH_GATE_ESTIMATOR_MODEL  the pinned model (default claude-sonnet-5-5)
  FINISH_GATE_ESTIMATOR_CACHE  a folder of cached answers (<hash>.json) read when WS has none (offline evaluation)
  FINISH_GATE_CLAUDE_BIN       the claude executable (default: claude on PATH, else ~/.local/bin/claude)
Returned (get()): {"estimates": {key: {"estimate", "method", "inputs", ...} | {"estimate": None, "why"}}, "source":
"cache" | "shared cache" | "call" | "off" | "unavailable", "model", "cost_usd", "seconds", "error", "hash"}. A call
that fails (no network, timeout, unreadable reply) gives source "unavailable" with the error: the gate reports it as
INFO and never blocks on it.

Usage (also the offline batch):  python skills_v2/tools/estimator.py WS [--keys K ...] [--model M] [--json OUT]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

DEFAULT_MODEL = "claude-sonnet-5-5"
PROMPT_VERSION = "2.7-1"
TIMEOUT_S = 120.0
CACHE_FILE = ".finish_gate_estimates.json"
MAX_BUDGET_USD = "1.00"

SYSTEM = """You are an independent hydrogeologist making quick hand estimates. You see only a groundwater modelling
request and the names of the answers it asks for; you have no model, no files and no tools. For every answer key
give an independent rough estimate in the key's unit (the unit at the end of the key name, e.g. _m, _m3_per_d,
_L_per_s, _mg_per_L, _C, _d, _yr, _pct, _m2_per_d), made by a simple method: Thiem / Theis / Hantush, Dupuit,
Darcy flux x area, a water or mass balance, plug-flow travel time, an analytical plume, 1-D conduction, Manning
normal depth, and so on. Rough is fine (a factor of 2 to 3); do not simulate. Where the request does not allow a
defensible estimate (the answer depends on details only a model resolves), give null and say why in one line.
For a level (a head, a stage, a temperature) whose change you estimate from a known baseline (the initial head,
the background temperature), give that baseline as "relative_to". Reply with ONLY one JSON object, no prose:
{"<key>": {"estimate": <number>, "method": "<one line>", "inputs": {"<name>": "<value unit>"},
"relative_to": <number, optional>}, "<key2>": {"estimate": null, "why": "<one line>"}}"""


def claude_bin() -> str | None:
    c = os.environ.get("FINISH_GATE_CLAUDE_BIN")
    if c and Path(c).is_file():
        return c
    w = shutil.which("claude")
    if w:
        return w
    h = Path.home() / ".local" / "bin" / "claude"
    return str(h) if h.exists() else None


ANSWER_TRAILER = re.compile(r"\n-{3,}[ \t]*\n+When you are done, write `?answer\.json`?.*\Z", re.S)


def request_body(text: str) -> str:
    """The request without the closing answer.json instructions (`---` / "When you are done, write answer.json ...":
    only the key names, which the call gets as a list): the same text whether or not a copy of the request kept it."""
    return ANSWER_TRAILER.sub("", (text or "").strip()).strip()


def cache_hash(request_text: str, keys, model: str) -> str:
    blob = json.dumps([PROMPT_VERSION, model, request_body(request_text), sorted(keys)], sort_keys=True)
    return hashlib.sha1(blob.encode()).hexdigest()[:16]


def prompt_of(request_text: str, keys) -> str:
    return ("Request:\n\n" + request_body(request_text) + "\n\nAnswer keys (estimate each):\n" +
            "\n".join(f"- {k}" for k in keys) + "\n")


def _parse(text: str, keys) -> dict:
    """The JSON object of the reply (the longest {...} from the first "{" that parses), keys outside the list
    dropped; a key the reply lacks or gives no number is {"estimate": None, "why": ...}."""
    text = re.sub(r"```(?:json)?", "", text or "").strip()
    start = text.find("{")
    d = None
    if start >= 0:
        ends = [i + 1 for i, ch in enumerate(text) if ch == "}" and i > start]
        for end in reversed(ends):
            try:
                d = json.loads(text[start:end])
                break
            except json.JSONDecodeError:
                continue
    if not isinstance(d, dict):
        raise ValueError("no JSON object in the reply")
    out = {}
    for k in keys:
        v = d.get(k)
        if isinstance(v, (int, float)) and not isinstance(v, bool):
            v = {"estimate": float(v), "method": ""}
        if not isinstance(v, dict):
            v = {"estimate": None, "why": "no estimate given"}
        e = v.get("estimate")
        if isinstance(e, str):
            try:
                e = float(e)
            except ValueError:
                e = None
        v["estimate"] = float(e) if isinstance(e, (int, float)) and not isinstance(e, bool) else None
        out[k] = v
    return out


def call(request_text: str, keys, model: str = DEFAULT_MODEL, timeout: float = TIMEOUT_S) -> dict:
    """One estimator call. {"estimates", "cost_usd", "seconds", "error", "model"}."""
    out = {"estimates": {}, "cost_usd": None, "seconds": None, "error": "", "model": model}
    exe = claude_bin()
    if exe is None:
        out["error"] = "no claude executable (FINISH_GATE_CLAUDE_BIN, PATH, ~/.local/bin)"
        return out
    cmd = [exe, "-p", "--model", model, "--output-format", "json", "--tools", "", "--no-session-persistence",
           "--safe-mode", "--max-budget-usd", MAX_BUDGET_USD, "--system-prompt", SYSTEM]
    env = dict(os.environ, CLAUDE_CODE_DISABLE_BACKGROUND_TASKS="1")
    t0 = time.time()
    with tempfile.TemporaryDirectory(prefix="estimator_") as td:     # an empty folder: nothing to discover
        try:
            p = subprocess.run(cmd, input=prompt_of(request_text, keys), capture_output=True, text=True,
                               timeout=timeout, cwd=td, env=env)
        except subprocess.TimeoutExpired:
            out["seconds"] = round(time.time() - t0, 1)
            out["error"] = f"timed out after {timeout:.0f} s"
            return out
        except OSError as e:
            out["error"] = f"{type(e).__name__}: {e}"
            return out
    out["seconds"] = round(time.time() - t0, 1)
    try:
        res = json.loads(p.stdout)
    except json.JSONDecodeError:
        out["error"] = f"no JSON from the CLI (rc {p.returncode}): {(p.stdout + p.stderr)[-300:]}"
        return out
    out["cost_usd"] = res.get("total_cost_usd")
    if res.get("is_error") or p.returncode != 0:
        out["error"] = f"the call failed: {str(res.get('result') or res.get('subtype') or p.stderr)[:300]}"
        return out
    try:
        out["estimates"] = _parse(res.get("result") or "", keys)
    except ValueError as e:
        out["error"] = f"{e}: {str(res.get('result'))[:200]}"
    return out


def _read(p: Path) -> dict | None:
    try:
        d = json.loads(p.read_text())
        return d if isinstance(d, dict) else None
    except (OSError, json.JSONDecodeError, UnicodeDecodeError):
        return None


def get(ws, request_text: str, keys, model: str | None = None, mode: str | None = None,
        timeout: float = TIMEOUT_S) -> dict:
    """The estimates for (request, keys): from WS/.finish_gate_estimates.json, else the shared cache folder, else one
    call (mode "on"), whose answer is then cached in WS (and in the shared folder when it is writable)."""
    model = model or os.environ.get("FINISH_GATE_ESTIMATOR_MODEL") or DEFAULT_MODEL
    mode = (mode or os.environ.get("FINISH_GATE_ESTIMATOR") or "on").lower()
    keys = list(keys)
    h = cache_hash(request_text, keys, model)
    base = {"estimates": {}, "source": "", "model": model, "cost_usd": None, "seconds": None, "error": "", "hash": h}
    if mode == "off":
        return dict(base, source="off")
    wf = Path(ws) / CACHE_FILE
    c = _read(wf) or {}
    if isinstance(c.get(h), dict) and c[h].get("estimates"):
        return dict(base, **{k: c[h][k] for k in ("estimates", "cost_usd", "seconds") if k in c[h]}, source="cache")
    shared = os.environ.get("FINISH_GATE_ESTIMATOR_CACHE")
    if shared:
        s = _read(Path(shared) / f"{h}.json")
        if s and s.get("estimates"):
            return dict(base, **{k: s[k] for k in ("estimates", "cost_usd", "seconds") if k in s},
                        source="shared cache")
    if mode == "cache":
        return dict(base, source="unavailable", error="not in the cache (mode cache: no call)")
    r = call(request_text, keys, model, timeout)
    if r["error"] or not r["estimates"]:
        return dict(base, source="unavailable", error=r["error"] or "empty reply", cost_usd=r["cost_usd"],
                    seconds=r["seconds"])
    rec = {"estimates": r["estimates"], "cost_usd": r["cost_usd"], "seconds": r["seconds"], "model": model,
           "keys": keys, "prompt_version": PROMPT_VERSION, "made": time.strftime("%Y-%m-%dT%H:%M:%S")}
    try:
        c[h] = rec
        tmp = wf.with_suffix(f".{os.getpid()}.tmp")
        tmp.write_text(json.dumps(c, indent=1))
        os.replace(tmp, wf)
    except OSError:
        pass
    if shared and os.access(shared, os.W_OK):
        try:
            (Path(shared) / f"{h}.json").write_text(json.dumps(rec, indent=1))
        except OSError:
            pass
    return dict(base, **{k: rec[k] for k in ("estimates", "cost_usd", "seconds")}, source="call")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("ws", type=Path)
    ap.add_argument("--keys", nargs="+")
    ap.add_argument("--request", type=Path)
    ap.add_argument("--model")
    ap.add_argument("--mode", choices=["on", "off", "cache"])
    ap.add_argument("--timeout", type=float, default=TIMEOUT_S)
    ap.add_argument("--json", type=Path)
    a = ap.parse_args(argv)
    req = (a.request or a.ws / ".request.md").read_text(errors="replace")
    keys = a.keys
    if not keys:
        kf = a.ws / ".finish_gate_keys"
        keys = [k.strip() for k in kf.read_text().split()] if kf.exists() else []
    r = get(a.ws, req, keys, a.model, a.mode, a.timeout)
    print(json.dumps(r, indent=1))
    if a.json:
        a.json.write_text(json.dumps(r, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
