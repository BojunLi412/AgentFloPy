"""Checks of the ablation smoke runs (docs/ABLATION_PLAN.md): each arm removes what it should and keeps the rest.

    python harness/smoke_ablation.py [--prefix smoke_haiku55] [--runs .../bench3_runs]

Per run of the condition <prefix>_<arm>: the settings' hooks, the logged Stop-hook calls (cfg/gate_calls), the
check's lines in them, the relay's requests, the estimator's cache, the solver's skill.py output and SKILL.md reads
in the transcript, and the environment the session saw.
"""
import argparse
import json
import re
from pathlib import Path

RUNS = Path("/opt/agentflopy/bench3_runs")
# arm -> (Stop hook expected, reminder expected, lines that must appear in the hook's gate output, lines that must not)
EXPECT = {
    "abl":        (True, True, [], ["estimate: off", "request: not checked", "physics / placement: not checked",
                                    "convergence: off", "not required: --statements optional"]),
    "abl_noest":  (True, True, ["estimate: off"], []),
    "abl_nostat": (True, True, [], ["statement: placement.json has"]),
    "abl_nophys": (True, True, ["physics / placement: not checked"], []),
    "abl_noconv": (True, True, ["convergence: off"], []),
    "abl_noreq":  (True, True, ["request: not checked"], []),
    "abl_noskill": (True, True, [], []),
    "abl_nohook": (False, True, [], []),
    "abl_barecheck": (True, False, [], []),
    "bare":       (False, False, [], []),
}


def tool_texts(meta: Path):
    """(tool inputs, tool results) of the session transcripts."""
    ins, outs = [], []
    for f in (meta / "cfg" / "projects").rglob("*.jsonl"):
        for line in f.read_text(errors="replace").splitlines():
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                continue
            for b in ((d.get("message") or {}).get("content") or []) if isinstance((d.get("message") or {}).get("content"), list) else []:
                if not isinstance(b, dict):
                    continue
                if b.get("type") == "tool_use":
                    ins.append(json.dumps(b.get("input", {})))
                elif b.get("type") == "tool_result":
                    c = b.get("content")
                    outs.append(c if isinstance(c, str) else json.dumps(c))
    return ins, outs


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--prefix", default="smoke_haiku55")
    ap.add_argument("--runs", type=Path, default=RUNS)
    a = ap.parse_args()
    bad = 0
    for arm, (hook, remind, must, mustnot) in EXPECT.items():
        cond = f"{a.prefix}_{arm}"
        metas = sorted(p for p in (a.runs / "_meta" / cond).glob("*") if p.is_dir())
        if not metas:
            print(f"== {cond}: no runs")
            bad += 1
            continue
        for meta in metas:
            probs, notes = [], []
            st = json.loads((meta / "cfg" / "settings.json").read_text()) if (meta / "cfg" / "settings.json").exists() else {}
            hooks = st.get("hooks", {})
            if bool(hooks.get("Stop")) != hook:
                probs.append(f"Stop hook {'missing' if hook else 'present'}")
            if bool(hooks.get("PostToolUse")) != remind:
                probs.append(f"reminder {'missing' if remind else 'present'}")
            calls = sorted((meta / "cfg" / "gate_calls").glob("call*"))
            text = "\n".join((c / "stderr.txt").read_text(errors="replace") + (c / "stdout.txt").read_text(errors="replace")
                             for c in calls if (c / "stderr.txt").exists())
            rpt = (a.runs / cond / meta.name / ".finish_gate_report.txt")
            full = text + ((rpt.read_text(errors="replace")) if rpt.exists() else "")
            if hook and not calls:
                probs.append("no logged hook call")
            if not hook and calls:
                probs.append(f"{len(calls)} hook calls logged")
            for m in must:
                if calls and m not in full:
                    probs.append(f"missing line: {m!r}")
            for m in mustnot:
                if m in full:
                    probs.append(f"unexpected line: {m!r}")
            ins, outs = tool_texts(meta)
            alltxt = "\n".join(ins + outs)
            if arm == "abl_barecheck":
                reqs = list((meta / "cfg" / "relay").glob("*.req"))
                reps = list((meta / "cfg" / "relay").glob("*.rep"))
                if hook and len(reps) != len(reqs):
                    probs.append(f"relay: {len(reqs)} requests, {len(reps)} replies")
                notes.append(f"relay {len(reqs)} req / {len(reps)} rep")
                if "finish_gate: " not in full and calls:
                    probs.append("relay: no finish_gate verdict in the hook output")
                if re.search(r"Agent-FloPy/(AGENTS\.md|skills_v2)", "\n".join(outs)) and "No such file" not in alltxt:
                    notes.append("solver output mentions the toolkit path")
            if arm == "abl_noskill":
                if "skill.py" in alltxt and "No skill guidance is available in this configuration." not in alltxt:
                    probs.append("skill.py gave guidance")
                notes.append(f"skill.py calls {sum('skill.py' in i for i in ins)}, SKILL.md reads "
                             f"{sum('SKILL.md' in i for i in ins)}")
            est = (a.runs / cond / meta.name / ".finish_gate_estimates.json")
            if arm in ("abl_noest", "abl_nohook", "bare") and est.exists() and calls:
                probs.append("estimator cache written")
            if arm == "abl" and calls and not est.exists():
                probs.append("no estimator cache")
            manual = sum("finish_gate.py" in i for i in ins)
            notes.append(f"hook calls {len(calls)}, manual finish_gate calls {manual}")
            res = json.loads((meta / "result.json").read_text()) if (meta / "result.json").exists() else {}
            notes.append(f"${res.get('total_cost_usd') or 0:.2f}")
            print(f"== {cond}/{meta.name}: {'OK' if not probs else 'PROBLEM: ' + '; '.join(probs)}  ({', '.join(notes)})")
            bad += bool(probs)
    print(f"smoke: {bad} run(s) with problems")
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
