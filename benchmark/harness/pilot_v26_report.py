"""Report of the v2.6 pilot (docs/PILOT_V26.md): statement files, finish-check blocks and how sessions ended, what
the solver changed after each block, the blocking items (for the false-positive review), time, cost and grades.

    python harness/pilot_v26_report.py [--conds opus_v26_pilot,sonnet55_v26_pilot,haiku55_v26_pilot]
                                       [--out results/pilot_v26] [--context opus_v25_nh,opus_bare_nh,...]

Sources per run: _meta/<cond>/<id>/{result.json, time.json, questions.json, cfg/gate_calls/callNN (harness/gate_log.py),
cfg/projects/**.jsonl (transcript)} and the final workspace <cond>/<id>. Writes <out>.txt (tables), <out>_runs.json
(per run) and <out>_items.json (every blocking item of every blocked hook call, with what happened to it next).
"""
import argparse
import json
import statistics
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
import validity as V  # noqa: E402

RUNS = P.runs_dir("bench3")
SET = P.set_dir("bench3")
STATEMENTS = {"estimate.json", "placement.json", "answer_provenance.json"}
NOT_INPUT = {".csv", ".lst", ".json", ".txt", ".png", ".log", ".py", ".md", ".pdf", ".jpg", ".svg", ".ipynb"}
CATS = [("statement", r"^statement:"), ("request", r"^request:"), ("physics", r"^physics\b"),
        ("placement-auto", r"^placement-auto\b|^placement \(results\)|^placement:? from the results"),
        ("placement", r"^placement\b"), ("provenance", r"^provenance\b"), ("estimate", r"^estimate\b"),
        ("convergence", r"^conver"), ("answer.json", r"^answer\.json"), ("session check", r"^session check"),
        ("simulation", r"^sim\b|^simulation\b|check_all|audit")]


def cat_of(text: str) -> str:
    for c, rx in CATS:
        if re.search(rx, text, re.I):
            return c
    return "other"


def load(p: Path, default=None):
    try:
        return json.loads(p.read_text())
    except (OSError, ValueError):
        return default


def model_dirs(ws: Path) -> list:
    return sorted({f.parent for f in ws.rglob("mfsim.nam")})


SKIP = {".hds", ".cbc", ".ucn", ".bud", ".trk", ".bin", ".grb", ".lst", ".pyc"}     # as harness/gate_log.py


def files_of(ws: Path) -> dict:
    """{relative path: content} with gate_log.py's filter; MF6 input files without their '#' comment lines (FloPy writes
    a dated header into every file it writes, so a rewrite with the same content is not a change)."""
    out = {}
    if not ws.is_dir():
        return out
    for f in ws.rglob("*"):
        if not f.is_file() or f.is_symlink():
            continue
        rel = f.relative_to(ws)
        if rel.parts[0] == "inputs" or f.suffix.lower() in SKIP or f.stat().st_size > 20e6:
            continue
        b = f.read_bytes()
        if f.suffix.lower() not in NOT_INPUT:
            b = b"\n".join(l for l in b.splitlines() if not l.lstrip().startswith(b"#"))
        out[str(rel)] = b
    return out


def classify_change(a: dict, b: dict) -> dict:
    """What changed from snapshot a to snapshot b."""
    changed = {k for k in set(a) | set(b) if a.get(k) != b.get(k)}
    sims = {str(Path(k).parent) for k in set(a) | set(b) if k.endswith("mfsim.nam")}
    def in_sim(k):
        return any(k == s or k.startswith(s.rstrip("/") + "/") or s == "." for s in sims)
    model = sorted(k for k in changed if in_sim(k) and Path(k).suffix.lower() not in NOT_INPUT
                   and not Path(k).name.startswith("."))
    old_sims = {str(Path(k).parent) for k in a if k.endswith("mfsim.nam")}
    def sim_of(k):
        best = ""
        for d in sorted(old_sims | sims, key=len):
            if d == "." or k.startswith(d.rstrip("/") + "/"):
                best = d
        return best
    new_sims = {str(Path(k).parent) for k in b if k.endswith("mfsim.nam")}
    kept = old_sims & new_sims
    # an edit: an input file of a simulation that exists before and after, changed or added (deleted folders are not edits)
    edited = sorted(k for k in model if sim_of(k) in kept and k in b)
    new_sim = sorted(new_sims - old_sims)
    removed_sims = sorted(old_sims - new_sims)
    pk = Counter(Path(k).suffix.lower().lstrip(".") or Path(k).name for k in edited)
    ans_a, ans_b = _answers(a), _answers(b)
    ans = sorted(k for k in set(ans_a) | set(ans_b)
                 if not _same(ans_a.get(k), ans_b.get(k)))
    return {"model_inputs": edited, "new_sim_folders": new_sim, "removed_sim_folders": removed_sims,
            "packages": dict(pk), "answers_changed": ans,
            "statements": sorted(k for k in changed if Path(k).name in STATEMENTS),
            "trace": "trace.json" in changed, "scripts": sorted(k for k in changed if k.endswith(".py"))}


def _answers(snap: dict) -> dict:
    try:
        d = json.loads(snap.get("answer.json", b"{}"))
        return {k: v for k, v in d.items() if isinstance(v, (int, float)) and not isinstance(v, bool)} if isinstance(d, dict) else {}
    except ValueError:
        return {}


def _same(x, y) -> bool:
    if x is None or y is None:
        return x is y
    return abs(x - y) <= 1e-6 * max(1.0, abs(x), abs(y))


def parse_call(d: Path) -> dict:
    j = load(d / "call.json", {})
    err = (d / "stderr.txt").read_text() if (d / "stderr.txt").exists() else ""
    verdict = next((l for l in err.splitlines() if l.startswith("finish_gate: PASS") or l.startswith("finish_gate: FAIL")), "")
    fails = [l[len("[FAIL] "):] for l in err.splitlines() if l.startswith("[FAIL] ")]
    keys = [json.loads(m.group(1)) for m in re.finditer(r'^\s+("(?:[^"\\]|\\.)*"): .*<- blocks until fixed or answered$', err, re.M)]
    more = sum(int(m.group(1)) for m in re.finditer(r"\.\.\. (\d+) more blocking items", err))
    st = {}
    for l in err.splitlines():
        m = re.match(r"^  (estimate\.json|placement\.json|provenance)(?: \([^)]*\))?: (.*)$", l)
        if m and m.group(1) == "estimate.json" and re.match(r"(written (before|after) the first reading|order not determined)", m.group(2)):
            st["estimate_order"] = m.group(2)          # v2.6.2: the INFO line on the estimate's order
        elif m and m.group(1) not in st:
            st[m.group(1)] = m.group(2)
    return {"name": d.name, "rc": j.get("rc"), "gate_s": j.get("gate_s"), "start": j.get("start"), "statements": st,
            "verdict": "PASS" if "PASS" in verdict else ("FAIL" if verdict else "none"),
            "released": "letting it stop" in err, "fails": fails, "keys": keys, "more_items": more,
            "snapshot": d / "ws"}


def _epoch(ts):
    from datetime import datetime
    try:
        return datetime.fromisoformat(str(ts).replace("Z", "+00:00")).timestamp()
    except ValueError:
        return None


WRITES = re.compile(r"write_text|json\.dump|>\s*\S*{f}|open\([^)]*{f}[^)]*['\"]w|cat\s*>+\s*\S*{f}|tee\s+\S*{f}")


def transcript_facts(meta: Path) -> dict:
    """From the session transcript: the solver's own finish-gate calls (times, verdicts), and the order of the first
    estimate.json write and the first answer write (a write_answer call, seen by its "[provenance]" output, or a
    direct write of answer.json)."""
    out = {"manual_gate_calls": [], "estimate_first": None, "answer_first": None, "tool_calls": 0}
    tr = sorted((meta / "cfg" / "projects").rglob("*.jsonl")) if (meta / "cfg" / "projects").is_dir() else []
    calls, idx = {}, 0
    for t in tr:
        for line in t.read_text(errors="replace").splitlines():
            try:
                e = json.loads(line)
            except ValueError:
                continue
            msg = e.get("message") if isinstance(e.get("message"), dict) else {}
            content = msg.get("content") if isinstance(msg.get("content"), list) else []
            for c in content:
                if c.get("type") == "tool_use":
                    idx += 1
                    inp = c.get("input", {}) or {}
                    txt = json.dumps(inp)
                    calls[c.get("id")] = (txt, _epoch(e.get("timestamp")))
                    path = str(inp.get("file_path", ""))
                    if out["estimate_first"] is None and (
                            (c.get("name") in ("Write", "Edit") and path.endswith("estimate.json"))
                            or (c.get("name") == "Bash" and "estimate.json" in txt
                                and re.search(WRITES.pattern.format(f="estimate\\.json"), txt))):
                        out["estimate_first"] = idx
                    if out["answer_first"] is None and (
                            (c.get("name") in ("Write", "Edit") and path.endswith("answer.json"))
                            or (c.get("name") == "Bash" and re.search(WRITES.pattern.format(f="answer\\.json"), txt))):
                        out["answer_first"] = idx
                if c.get("type") == "tool_result":
                    res = c.get("content")
                    if isinstance(res, list):
                        res = " ".join(x.get("text", "") for x in res if isinstance(x, dict))
                    res = str(res)
                    if out["answer_first"] is None and "[provenance]" in res:
                        out["answer_first"] = idx
                    txt, ts = calls.get(c.get("tool_use_id"), ("", None))
                    if "finish_gate.py" in txt:
                        out["manual_gate_calls"].append({"t": ts, "pass": "finish_gate: PASS" in res})
    out["tool_calls"] = idx
    return out


def run_report(cond: str, rec: dict, key: dict, reg: dict, set_name: str = "bench3", runs: Path = None) -> dict:
    tid = rec["id"]
    runs = runs or RUNS
    meta, ws = runs / "_meta" / cond / tid, runs / cond / tid
    res, tm = load(meta / "result.json", {}), load(meta / "time.json", {})
    r = {"cond": cond, "task": tid, "tier": rec.get("tier"), "done": (meta / "result.json").exists(),
         "error": bool(res.get("is_error")), "cost": res.get("total_cost_usd"), "turns": res.get("num_turns"),
         "minutes": round(tm.get("seconds", 0) / 60, 1), "question_round": (meta / "questions.json").exists()}
    if not r["done"]:
        return r
    j = V.judge(set_name, rec, key, ws, meta, reg, cond)
    r.update(agreement=j["agreement"], validity=j["validity"])
    calls = [parse_call(d) for d in sorted((meta / "cfg" / "gate_calls").glob("call*"))] \
        if (meta / "cfg" / "gate_calls").is_dir() else []
    r["hook_calls"] = len(calls)
    r["blocks"] = sum(c["rc"] == 2 for c in calls)
    r["gate_minutes"] = round(sum(c["gate_s"] or 0 for c in calls) / 60, 1)
    last = calls[-1] if calls else None
    r["ending"] = ("no hook call" if not last else "validated" if last["verdict"] == "PASS" and last["rc"] == 0
                   else "released after repeated blocking" if last["released"]
                   else "hook did not finish" if last["rc"] is None else f"other (rc {last['rc']}, {last['verdict']})")
    r["first_call_pass"] = bool(calls) and calls[0]["verdict"] == "PASS"
    if last and "TIMEOUT" in str(res.get("error", "")) or r["minutes"] >= 119.9:
        r["ending"] = "time limit (120 min)" + (f" after {r['blocks']} block(s)" if r["blocks"] else "")
    fin = last["statements"] if last else {}
    def st_kind(v):
        if v is None:
            return "no hook call"
        if v.startswith("none; answered in trace.json"):
            return "answered instead"
        if v.startswith("missing"):
            return "missing"
        if v.startswith("not checked"):
            return "not checked (tool error)"
        m = re.match(r"(\d+) (?:key|feature)\(s\)", v)
        return "written" if m and int(m.group(1)) > 0 else "written, empty"
    r["gate_estimate"] = st_kind(fin.get("estimate.json"))
    r["gate_placement"] = st_kind(fin.get("placement.json"))
    pv = fin.get("provenance", "")
    m = re.search(r"(\d+) without provenance", pv)
    r["gate_provenance"] = "no hook call" if not pv else ("all keys" if m and m.group(1) == "0" else f"{m.group(1) if m else '?'} keys without")
    eo = fin.get("estimate_order", "")
    r["estimate_order"] = ("" if not eo else "before, unchanged" if eo.startswith("written before") and "unchanged" in eo
                           else "before, changed since" if eo.startswith("written before")
                           else "after" if eo.startswith("written after") else "not determined")
    r["first_hook_start"] = calls[0]["start"] if calls else None
    r["est_at_first_hook"] = bool(calls) and (calls[0]["snapshot"] / "estimate.json").exists()
    # statements at the end: final workspace (binaries stripped, text files intact)
    keys = rec["keys"]
    est = load(ws / "estimate.json")
    prov = load(ws / "answer_provenance.json", {})
    trace = load(ws / "trace.json", {})
    r["estimate"] = ("missing" if est is None else "invalid" if not isinstance(est, dict) else
                     "all keys" if all(k in est for k in keys) else f"{sum(k in est for k in keys)}/{len(keys)} keys")
    pl = load(ws / "placement.json")
    no_feat = isinstance(trace, dict) and any(k.lower() == "statement:placement" for k in trace)
    r["placement"] = ("missing" + (" (answered: no features)" if no_feat else "") if pl is None else
                      "invalid" if not isinstance(pl, dict) or not isinstance(pl.get("features"), list) else
                      f"{len(pl['features'])} features")
    pk = (prov or {}).get("keys", {}) if isinstance(prov, dict) else {}
    r["provenance"] = f"{sum(k in pk for k in keys)}/{len(keys)} keys"
    r["trace_entries"] = len(trace) if isinstance(trace, dict) else 0
    r.update(transcript_facts(meta))
    r["estimate_before_answer"] = (None if r["estimate_first"] is None or r["answer_first"] is None
                                   else r["estimate_first"] < r["answer_first"])
    mg = r.pop("manual_gate_calls")
    t0 = r.get("first_hook_start")
    r["manual_gate_calls"] = len(mg)
    r["manual_gate_before_hook"] = sum(1 for m in mg if t0 is None or (m["t"] or 0) < t0)
    r["manual_gate_pass_before_hook"] = sum(1 for m in mg if m["pass"] and (t0 is None or (m["t"] or 0) < t0))
    # each blocked call: its items and what changed before the next call (or the final workspace)
    items, steps = [], []
    final = files_of(ws)
    for i, c in enumerate(calls):
        if c["rc"] != 2:
            continue
        before = files_of(c["snapshot"])
        nxt = calls[i + 1] if i + 1 < len(calls) else None
        after = files_of(nxt["snapshot"]) if nxt else final
        ch = classify_change(before, after)
        steps.append({"call": c["name"], "n_items": len(c["fails"]) + c["more_items"], **ch,
                      "next_verdict": nxt["verdict"] if nxt else "(end)"})
        tr_after = _trace_keys(after)
        for f in c["fails"]:
            items.append({"cond": cond, "task": tid, "call": c["name"], "category": cat_of(f), "text": f[:600],
                          "still_failing_next": bool(nxt) and f in nxt["fails"]})
        for k in c["keys"]:
            items.append({"cond": cond, "task": tid, "call": c["name"], "category": "key", "key": k,
                          "answered_in_trace": k.lower() in tr_after,
                          "still_listed_next": bool(nxt) and k in nxt["keys"]})
    r["steps"] = steps
    r["items"] = items
    return r


def _trace_keys(snap: dict) -> set:
    try:
        d = json.loads(snap.get("trace.json", b"{}"))
        return {k.lower() for k in d} if isinstance(d, dict) else set()
    except ValueError:
        return set()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--conds", default="opus_v26_pilot,sonnet55_v26_pilot,haiku55_v26_pilot")
    ap.add_argument("--context", default="opus_v25_nh,opus_bare_nh,sonnet55_v25_nh,sonnet55_bare_nh,haiku55_v25_nh,haiku55_bare_nh")
    ap.add_argument("--out", default=str(P.ROOT / "results" / "pilot_v26"))
    a = ap.parse_args()
    recs = {json.loads(x)["id"]: json.loads(x) for x in (SET / "tasks.jsonl").read_text().splitlines() if x.strip()}
    key = json.loads((SET / "key" / "answers.json").read_text())
    reg = V.register()
    runs = []
    for c in a.conds.split(","):
        for tid in sorted(p.name for p in (RUNS / "_meta" / c).iterdir()) if (RUNS / "_meta" / c).is_dir() else []:
            runs.append(run_report(c, recs[tid], key[tid], reg))
    done = [r for r in runs if r["done"]]
    L = [f"v2.6 pilot: {len(done)} finished runs of {len(runs)} started ({a.conds})", ""]
    by = defaultdict(list)
    for r in done:
        by[r["cond"]].append(r)

    def row(name, f):
        return f"  {name:38s} " + " | ".join(f"{f(by[c]):>18s}" for c in a.conds.split(","))
    L.append(f"  {'':38s} " + " | ".join(f"{c.split("_")[0]:>18s}" for c in a.conds.split(",")))
    n = lambda rs, p: f"{sum(1 for r in rs if p(r))}/{len(rs)}"  # noqa: E731
    L += ["1. Statement files (the finish check's verdict at the session's last hook call)",
          row("estimate.json written and checked", lambda rs: n(rs, lambda r: r["gate_estimate"] == "written")),
          row("  answered in trace.json instead", lambda rs: n(rs, lambda r: r["gate_estimate"] == "answered instead")),
          row("  written before answer.json", lambda rs: n(rs, lambda r: r["estimate_before_answer"] is True)),
          row("  order (v2.6.2 check): before, unchanged", lambda rs: n(rs, lambda r: r.get("estimate_order") == "before, unchanged")),
          row("  order: before, changed since", lambda rs: n(rs, lambda r: r.get("estimate_order") == "before, changed since")),
          row("  order: after the first reading", lambda rs: n(rs, lambda r: r.get("estimate_order") == "after")),
          row("  order: not determined", lambda rs: n(rs, lambda r: r.get("estimate_order") == "not determined")),
          row("  estimate.json in the 1st hook call", lambda rs: n(rs, lambda r: r.get("est_at_first_hook") is True)),
          row("placement.json written and checked", lambda rs: n(rs, lambda r: r["gate_placement"] == "written")),
          row("  answered in trace.json instead", lambda rs: n(rs, lambda r: r["gate_placement"] == "answered instead")),
          row("  written, check crashed (not checked)", lambda rs: n(rs, lambda r: r["gate_placement"].startswith("not checked"))),
          row("provenance for every key", lambda rs: n(rs, lambda r: r["gate_provenance"] == "all keys")),
          row("trace.json used", lambda rs: n(rs, lambda r: r["trace_entries"] > 0)),
          "2. Finish check (Stop hook) and how the session ended",
          row("passed at the first hook call", lambda rs: n(rs, lambda r: r["first_call_pass"])),
          row("blocked at least once", lambda rs: n(rs, lambda r: r["blocks"] > 0)),
          row("ended validated (last call PASS)", lambda rs: n(rs, lambda r: r["ending"] == "validated")),
          row("  of them after 1 or 2 blocks", lambda rs: n(rs, lambda r: r["ending"] == "validated" and r["blocks"] > 0)),
          row("released after 2 blocks, still FAIL", lambda rs: n(rs, lambda r: r["ending"].startswith("released"))),
          row("time limit (120 min)", lambda rs: n(rs, lambda r: r["ending"].startswith("time limit"))),
          row("other", lambda rs: n(rs, lambda r: not r["ending"].startswith(("validated", "released", "time limit")))),
          row("solver ran the finish check itself", lambda rs: n(rs, lambda r: r["manual_gate_calls"] > 0)),
          row("  before the first hook call", lambda rs: n(rs, lambda r: r["manual_gate_before_hook"] > 0)),
          row("  and saw it PASS before the hook", lambda rs: n(rs, lambda r: r["manual_gate_pass_before_hook"] > 0)),
          "3. After each block (until the next call or the end)",
          row("blocks", lambda rs: str(sum(len(r["steps"]) for r in rs))),
          row("  existing model's inputs edited", lambda rs: str(sum(bool(s["model_inputs"]) for r in rs for s in r["steps"]))),
          row("  new simulation folders only", lambda rs: str(sum(not s["model_inputs"] and bool(s["new_sim_folders"]) for r in rs for s in r["steps"]))),
          row("  answers changed", lambda rs: str(sum(bool(s["answers_changed"]) for r in rs for s in r["steps"]))),
          row("  only statements / trace.json changed", lambda rs: str(sum(not s["model_inputs"] and not s["new_sim_folders"] and not s["answers_changed"] and (bool(s["statements"]) or s["trace"]) for r in rs for s in r["steps"]))),
          row("  nothing changed", lambda rs: str(sum(not s["model_inputs"] and not s["new_sim_folders"] and not s["answers_changed"] and not s["statements"] and not s["trace"] for r in rs for s in r["steps"]))),
          "5. Time and cost",
          row("minutes, median", lambda rs: f"{statistics.median(r['minutes'] for r in rs):.1f}" if rs else "-"),
          row("minutes, max", lambda rs: f"{max(r['minutes'] for r in rs):.1f}" if rs else "-"),
          row("minutes in hook calls, total", lambda rs: f"{sum(r['gate_minutes'] for r in rs):.0f}"),
          row("cost $, total", lambda rs: f"{sum(r['cost'] or 0 for r in rs):.2f}"),
          row("cost $, mean per run", lambda rs: f"{sum(r['cost'] or 0 for r in rs) / max(1, len(rs)):.2f}"),
          "6. Grades (secondary)",
          row("agreement right", lambda rs: n(rs, lambda r: r["agreement"] == "CORRECT")),
          row("validity right", lambda rs: n(rs, lambda r: r["validity"] == "CORRECT")), ""]
    items = [i for r in done for i in r["items"]]
    L.append("4. Blocking items by check (all blocked hook calls; FAIL lines, keys listed separately)")
    cc = Counter((i["cond"].split("_")[0], i["category"]) for i in items if i["category"] != "key")
    for cat in sorted({c for _, c in cc}):
        L.append(f"  {cat:24s} " + "  ".join(f"{m}: {cc[(m, cat)]}" for m in ("opus", "sonnet55", "haiku55")))
    L.append("")
    L.append("Per run")
    for r in runs:
        if not r["done"]:
            L.append(f"  {r['cond']:20s} {r['task']:6s} not finished")
            continue
        L.append(f"  {r['cond']:20s} {r['task']:6s} {r['agreement']:8s} {r['ending']:34s} blocks {r['blocks']} "
                 f"est {r['gate_estimate'][:12]:12s} place {r['gate_placement'][:12]:12s} prov {r['gate_provenance'][:9]:9s} trace {r['trace_entries']:2d} "
                 f"{r['minutes']:5.1f} min ${r['cost'] or 0:.2f}"
                 + "".join(f"\n      after {s['call']}: model edits {len(s['model_inputs'])} files {s['packages'] or ''}, new sims {s['new_sim_folders'] or '-'}, answers "
                           f"{s['answers_changed'] or '-'}, statements {s['statements'] or '-'}, trace {s['trace']}, next {s['next_verdict']}"
                           for s in r["steps"]))
    # context: the same tasks in the older runs (different Claude Code version; not a fair comparison)
    L += ["", "Context only (older runs, Claude Code 2.1.293, not a fair comparison): agreement right on the pilot tasks"]
    tids = sorted({r["task"] for r in runs})
    for c in a.context.split(","):
        ok = sum(V.judge("bench3", recs[t], key[t], RUNS / c / t, RUNS / "_meta" / c / t, reg, c)["agreement"] == "CORRECT"
                 for t in tids if (RUNS / "_meta" / c / t / "result.json").exists())
        L.append(f"  {c:20s} {ok}/{len(tids)}")
    Path(a.out + ".txt").write_text("\n".join(L) + "\n")
    Path(a.out + "_runs.json").write_text(json.dumps([{k: v for k, v in r.items() if k != "items"} for r in runs], indent=1, default=str))
    Path(a.out + "_items.json").write_text(json.dumps(items, indent=1))
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    sys.exit(main())
