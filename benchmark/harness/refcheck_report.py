"""Reference check, part 3: one evidence row per task and the summary tables.

    python harness/refcheck_report.py --dir docs/reviews/refcheck_2026-11-10 [--triage FILE.json]

Reads rerun.json (harness/refcheck_rerun.py --stage summary) and consensus.json (harness/refcheck_consensus.py) in
--dir, the earlier review records and the adjudication register, and writes tasks.csv and summary.txt there.
No answer value is read or written.

Evidence per task
  rerun      does the reference script, run again on a copy, give the stored key
  health     the fresh MF6 runs: all ended normally, no time step left unconverged
  toolkit    FAIL lines of the agent toolkit's own checks on the fresh reference run (check_all, physics, converge);
             a triage file (--triage: {"<set>/<id>": {"class": "false_positive" | "real" | "open", "note": ...}})
             says what a FAIL turned out to be
  solvers    how many independent runs agree with the key, and whether Opus backs it
  reviewer   an earlier independent review of this reference (second review, re-check, blind re-solve) and its verdict
  register   an adjudication on record (B1 reference incorrect, B2 several readings, C undetermined, A agent error)

Class
  RECORDED_ISSUE   the register holds B1 / B2 / C for this task (the key is kept, the validity score uses the register)
  PROPOSED_ISSUE   an independent maintainer of this check proposes B1 / B2 / C; not on the register until the owner
                   approves it
  OPEN             something of this check is unresolved (named in the column "open")
  CONFIRMED_REVIEW reproduced, and an independent reviewer confirmed the reference
  CONFIRMED_BARE   reproduced, no reviewer, key matched by toolkit-free runs of at least two models
  SUPPORTED        reproduced, no reviewer, key matched by Opus and by at least one other model (any arm)
  WEAK             reproduced, but matched by one model only and never reviewed
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402

OK_VERDICTS = {"REFERENCE_OK", "CONFIRMED", "REPAIRED", "REFERENCE_OK_SHARED_MISTAKE"}
NEUTRAL = {"FLAG_CLEARED"}      # a maintainer cleared a toolkit flag: not a review of the whole reference


def reviews() -> dict:
    """{task id: [(source, verdict, confidence)]} from the review records (labels only)."""
    out = collections.defaultdict(list)
    C = P.set_dir("bench5") / "review"
    for g in ("starter", "calibration", "sens_uncert", "seawater", "special_sites", "scenarios", "remediation",
              "subsidence"):
        for i, v in json.loads((C / g / "verdicts.json").read_text()).items():
            if isinstance(v, dict) and not i.startswith("_"):
                out[i].append(("second review 2026-10-08", v.get("verdict"), v.get("confidence")))
    for g in ("su", "sb_rd"):
        for i in json.loads((C / "blind2" / g / "blind_answers.json").read_text()):
            if not i.startswith("_"):
                out[i].append(("strictly blind re-solve 2026-10-08", "CONFIRMED", None))
    for i, v in json.loads((C / "redo3" / "verdicts_redo3.json").read_text()).items():
        out[i].append(("narrow redo 2026-10-08", v.get("verdict"), None))
    for part in json.loads((C / "postrun" / "verdicts_postrun.json").read_text()).values():
        for i, v in part.items() if isinstance(part, dict) else []:
            if isinstance(v, dict) and "verdict" in v:
                out[i].append(("post-run review 2026-10-09", v.get("verdict"), v.get("confidence")))
    for s in ("expert", "bench4"):
        f = P.ROOT / "docs" / "reviews" / "refcheck_2026-10-07" / s / "verdicts.json"
        for i, v in json.loads(f.read_text()).items():
            if isinstance(v, dict):
                out[i].append(("re-check 2026-10-07", v.get("verdict"), v.get("confidence")))
    F = P.set_dir("frontier") / "review"
    for g in ("cp", "ds", "mm_op", "sw_rp"):
        for i, v in json.loads((F / g / "verdicts.json").read_text()).items():
            out[i].append(("blind re-solve 2026-10-12", v.get("verdict"), None))
    return out


ANALYTIC = re.compile(r"analytic|closed[- ]form|hand calc|theis|thiem|dupuit|ogata|hantush|glover|neuman|"
                      r"cooper|ghyben|exact solution|superpos|carslaw|van genuchten", re.I)


def analytic_checks() -> dict:
    """{(set, id): the builder's verification note names an analytical or hand solution} (a word search only)."""
    out = {}
    for s in ("bench3", "expert", "bench4", "bench5", "frontier"):
        key = json.loads((P.set_dir(s) / "key" / "answers.json").read_text())
        for i, e in key.items():
            out[(s, i)] = bool(ANALYTIC.search(json.dumps(e.get("verification", ""))))
    return out


GOOD = {"FALSE_ALARM", "NOT_ANSWER_RELEVANT", "PRESCRIBED_BY_REQUEST", "KEY_ROBUST", "REAL_NO_EFFECT",
        "DOCUMENTED_ROBUST"}
WATCH = {"KEY_SENSITIVE", "REAL_KEY_SENSITIVE"}
BAD = {"KEY_OUTSIDE", "REAL_KEY_OUTSIDE"}


def maintainer(d: Path, ids: dict) -> dict:
    """Triage entries from the independent maintainers' verdict files in --dir (maintainer*/verdicts*.json). Only
    the labels, the confidence and distances in tolerances are read; adjudicated or accepted answer values stay in
    the files. ids: {task id: set}."""
    out = collections.defaultdict(dict)
    for f in sorted(d.glob("maintainer*/verdicts*.json")):
        for i, v in json.loads(f.read_text()).items():
            if i not in ids or not isinstance(v, dict):
                continue
            e = out[f"{ids[i]}/{i}"]
            who = f"independent maintainer 2026-11-10 ({f.parent.name}/{f.name})"
            if "result" in v:                                   # triage of a toolkit flag
                res = v["result"]
                rank = {"false_positive": 0, "sensitive": 1, "open": 2, "real": 3}
                cls = ("false_positive" if res in GOOD else "sensitive" if res in WATCH else "real" if res in BAD else "open")
                if rank[cls] >= rank.get(e.get("class", "false_positive"), 0):
                    e["class"] = cls
                if cls == "false_positive":
                    e.setdefault("reviews", []).append((who, "FLAG_CLEARED", v.get("confidence")))
                e.setdefault("flag_results", []).append(f"{res}" + (f" {v['largest_shift_tol']} tol" if v.get("largest_shift_tol") not in (None, 0) else ""))
                if v.get("class") in ("B1", "B2", "C"):
                    e["proposed"] = "/".join(sorted(set(filter(None, e.get("proposed", "").split("/"))) | {v["class"]}))
            else:                                               # adjudication of the reference itself
                if v.get("class") == "A":
                    e.setdefault("reviews", []).append((who, "REFERENCE_OK", v.get("confidence")))
                    e["consensus"] = "explained"
                elif v.get("class") in ("B1", "B2", "C"):
                    e["proposed"] = "/".join(sorted(set(filter(None, e.get("proposed", "").split("/"))) | {v["class"]}))
                    e.setdefault("reviews", []).append((who, f"PROPOSED_{v['class']}", v.get("confidence")))
                if str(v.get("reproduction", "")).startswith("REPRODUCED_BY_WORKFLOW"):
                    e["rerun"] = "REPRODUCED_BY_WORKFLOW"
            if v.get("distance_tol"):
                e["distance_tol"] = v["distance_tol"]
    return out


def role(row: dict) -> str:
    if row["set"] in ("bench3", "frontier"):
        return "development"
    if row["set"] == "bench5":
        return "development" if row.get("split") == "dev" else "held-out"
    return "held-out"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", type=Path, required=True)
    ap.add_argument("--triage", type=Path)
    a = ap.parse_args()
    rerun = {(r["set"], r["id"]): r for r in json.loads((a.dir / "rerun.json").read_text())}
    cons = {(r["set"], r["id"]): r for r in json.loads((a.dir / "consensus.json").read_text())}
    triage = json.loads(a.triage.read_text()) if a.triage and a.triage.exists() else {}
    for k, e in maintainer(a.dir, {i: s for s, i in cons}).items():
        triage[k] = {**triage.get(k, {}), **e}
    rev = reviews()
    for k, e in triage.items():
        for item in e.get("reviews", []) if isinstance(e, dict) else []:
            rev[k.split("/")[1]].append(tuple(item))
    ana = analytic_checks()
    rows = []
    for k, c in cons.items():
        r = rerun.get(k, {})
        h = r.get("health") or {}
        tk = r.get("toolkit") or {}
        tri = triage.get(f"{k[0]}/{k[1]}", {})
        rv = rev.get(k[1], [])
        last = rv[-1] if rv else None
        fails = {n: (tk.get(n) or {}).get("n_fail", 0) for n in ("check_all", "physics", "converge")}
        errs = [n for n in ("check_all", "physics", "converge") if (tk.get(n) or {}).get("rc") not in (0, 1, None)]
        open_ = []
        rerun_status = tri.get("rerun") if r.get("status") == "PARTIAL" and tri.get("rerun") else r.get("status", "NOT_RUN")
        if rerun_status not in ("REPRODUCED", "WITHIN_TOL", "REPRODUCED_BY_WORKFLOW"):
            open_.append(f"rerun {rerun_status}")
        # judged on the simulations run last (an answer is read from those); a search loop may hold a run that is
        # meant to fail (an infeasible trial rate), which the columns mf6_runs / mf6_normal still show
        if tk.get("checked_sims") and tk.get("checked_normal", 0) < tk["checked_sims"] and tri.get("health") != "explained":
            open_.append("a last-run simulation did not end normally")
        if tk.get("checked_unconverged_steps") and tri.get("health") != "explained":
            open_.append(f"{tk['checked_unconverged_steps']} unconverged time steps in the last-run simulations")
        if rerun_status in ("REPRODUCED", "WITHIN_TOL") and not tk.get("checked_sims") and tri.get("health") != "explained":
            open_.append("no MF6 listing left to check")
        if sum(fails.values()) and tri.get("class") not in ("false_positive", "sensitive"):
            open_.append("toolkit FAIL " + (tri.get("class") or "not triaged"))
        if not sum(fails.values()) and tri.get("class") in ("open", "real"):
            open_.append("toolkit WARN " + tri["class"])
        if "OPUS_DISPUTES" in c["flags"] and not set(c["register"]) & {"B1", "B2", "C", "A"} and tri.get("consensus") != "explained":
            open_.append("Opus runs dispute the key")
        full = [x for x in rv if x[1] not in NEUTRAL]
        last = full[-1] if full else None
        if last and last[1] not in OK_VERDICTS and not last[1].startswith("PROPOSED_") and not (last[1] in ("AMBIGUOUS_TEXT", "REFERENCE_WRONG", "STYLE_RULE_BROKEN", "PROBLEM")):
            open_.append(f"review verdict {last[1]}")
        reviewed_ok = any(v in OK_VERDICTS for _, v, _ in rv) or any(
            v in ("AMBIGUOUS_TEXT", "REFERENCE_WRONG", "STYLE_RULE_BROKEN", "PROBLEM") for _, v, _ in rv)  # found and fixed then
        reviewed_ok = reviewed_ok or "A" in c["register"]            # adjudicated: the reference stands
        if set(c["register"]) & {"B1", "B2", "C"}:
            cls = "RECORDED_ISSUE"
        elif tri.get("proposed"):
            cls = "PROPOSED_ISSUE"
            open_ = [f"independent maintainer proposes {tri['proposed']} (needs the owner's approval)"] + open_
        elif open_:
            cls = "OPEN"
        elif reviewed_ok:
            cls = "CONFIRMED_REVIEW"
        elif len(c["bare_match_models"]) >= 2:
            cls = "CONFIRMED_BARE"
        elif "opus" in c["match_models"] and len(c["match_models"]) >= 2:
            cls = "SUPPORTED"
        else:
            cls = "WEAK"
        rows.append({
            "set": k[0], "id": k[1], "tier": c["tier"], "role": role(c), "class": cls, "open": "; ".join(open_),
            "rerun": rerun_status, "rerun_max_tol_frac": r.get("max_tol_frac"),
            "rerun_seconds": r.get("seconds"), "mf6_runs": h.get("sims"), "mf6_normal": h.get("normal"),
            "unconverged_steps": h.get("nonconverged_steps"), "last_runs_checked": tk.get("checked_sims"),
            "last_runs_normal": tk.get("checked_normal"), "last_runs_unconverged_steps": tk.get("checked_unconverged_steps"), "max_budget_discrepancy_pct": h.get("max_abs_discrepancy_pct"),
            "check_all_fail": fails["check_all"], "physics_fail": fails["physics"], "converge_fail": fails["converge"],
            "check_all_warn": (tk.get("check_all") or {}).get("n_warn"), "physics_warn": (tk.get("physics") or {}).get("n_warn"),
            "converge_warn": (tk.get("converge") or {}).get("n_warn"), "toolkit_errors": ",".join(errs),
            "toolkit_triage": tri.get("class", ""), "maintainer_flag_results": "; ".join(tri.get("flag_results", [])),
            "note": tri.get("note", ""),
            "builder_analytical_check": "yes" if ana.get(k) else "",
            "runs": c["runs"], "match": c["match"], "opus_match": f"{c['opus_match']}/{c['opus_runs']}",
            "bare_match_models": "+".join(c["bare_match_models"]), "match_models": "+".join(c["match_models"]),
            "rival_size": c["rival"], "rival_models": "+".join(c["rival_models"]), "rival_tol_frac": c.get("rival_tol_frac"),
            "rival_recorded_as": c.get("rival_recorded_as") or "", "accepted_alternative_runs": c["alt"],
            "reviews": " | ".join(f"{s}: {v}" + (f" ({cf})" if cf else "") for s, v, cf in rv),
            "register": "+".join(c["register"]),
        })
    with open(a.dir / "tasks.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    lines = []
    order = ["CONFIRMED_REVIEW", "CONFIRMED_BARE", "SUPPORTED", "WEAK", "RECORDED_ISSUE", "PROPOSED_ISSUE", "OPEN"]
    groups = [("all 319", lambda r: True), ("the 311: held-out 164", lambda r: r["role"] == "held-out"),
              ("the 311: development 147", lambda r: r["role"] == "development" and r["set"] != "frontier"),
              ("frontier pilot 8", lambda r: r["set"] == "frontier")]
    for s in ("bench3", "expert", "bench4", "bench5"):
        groups.append((f"set {s}", lambda r, s=s: r["set"] == s))
    lines.append("tasks | " + " | ".join(order) + " | rerun: exact / within tol or by the builder's workflow / other")
    for name, sel in groups:
        g = [r for r in rows if sel(r)]
        c = collections.Counter(r["class"] for r in g)
        rr = collections.Counter(r["rerun"] for r in g)
        ok2 = rr["WITHIN_TOL"] + rr["REPRODUCED_BY_WORKFLOW"]
        lines.append(f"{name:26s} {len(g):4d} | " + " | ".join(f"{c[o]:4d}" for o in order) +
                     f" | {rr['REPRODUCED']} / {ok2} / {len(g) - rr['REPRODUCED'] - ok2}")
    lines.append("")
    lines.append("builder's verification note names an analytical or hand solution: " + ", ".join(
        f"{name} {sum(1 for r in rows if sel(r) and r['builder_analytical_check'])}/{sum(1 for r in rows if sel(r))}"
        for name, sel in groups[:4]))
    lines.append("")
    for cls in ("OPEN", "PROPOSED_ISSUE", "WEAK", "RECORDED_ISSUE"):
        g = [r for r in rows if r["class"] == cls]
        lines.append(f"{cls} ({len(g)}):")
        for r in g:
            lines.append(f"  {r['set']:8s} {r['id']:6s} {r['role']:11s} match {r['match']}/{r['runs']} Opus {r['opus_match']} "
                         f"| {r['open'] or r['register'] or '-'} | {r['reviews'] or 'no reviewer'}")
    (a.dir / "summary.txt").write_text("\n".join(lines) + "\n")
    try:
        print("\n".join(lines))
    except BrokenPipeError:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
