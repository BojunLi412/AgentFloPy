"""One row per run of the study: results/runs.jsonl and the index of the problems, problems.csv.

    python release/collect_runs.py OUT_DIR        (in the private benchmark repository, where the run folders are)

runs.jsonl   every run that the paper counts: the 23 combinations of condition and LLM on the 311 problems written for the
             benchmark (7,153 runs) and the six combinations on the 17 problems on published models (102 runs).
             A row gives the graded status, every requested value as reported with its reference value, its tolerance
             and its error in units of the tolerance, the time, the cost, and the calls of the final check.
problems.csv the 328 problems: folder, part (development or test), tier, class, model types, packages.

The rows are graded here with harness/grade.py against key/answers.json, as for the tables and figures of the paper.
"""
import csv
import json
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "harness"))
import grade as G  # noqa: E402
import paths as P  # noqa: E402
import pilot_v26_report as PR  # noqa: E402
import verify_ablation as VA  # noqa: E402

LLM = {"opus": "Opus 5.5", "sonnet55": "Sonnet 5.5", "haiku55": "Haiku 5.5"}
# condition of the runner -> (name as in Fig. 10 of the paper, LLMs that ran it)
CONDITIONS = {
    "abl_full": ("AgentFloPy", "opus sonnet55 haiku55"),
    "abl_bare": ("General coding agent", "opus sonnet55 haiku55"),
    "abl_barecheck": ("Final check only (no toolkit)", "opus sonnet55 haiku55"),
    "abl_nohook": ("Final check not enforced", "sonnet55 haiku55"),
    "abl_noskill": ("Skill text hidden", "sonnet55 haiku55"),
    "abl_noest": ("Independent estimator off", "sonnet55 haiku55"),
    "abl_nostat": ("Statements not required", "sonnet55 haiku55"),
    "abl_nophys": ("Physics / placement checks off", "sonnet55 haiku55"),
    "abl_noconv": ("Convergence reruns off", "sonnet55 haiku55"),
    "abl_noreq": ("Request trace off", "sonnet55 haiku55"),
}
SETS = ["bench3", "expert", "bench4", "bench5"]
TIER = {"S": "Starter", "E": "Easy", "M": "Medium", "H": "Hard", "X": "Expert", "P": "Published model"}


def part(s, rec):
    """Development or test: the sets expert and bench4 and the problems of bench5 that are not marked dev are test problems."""
    return "test" if s in ("expert", "bench4", "real") or (s == "bench5" and rec.get("split") != "dev") else "development"


def klass(rec):
    """Problem class from the model types and packages of the problem (the eight classes of the paper)."""
    ms = {str(m).upper().rstrip("6") for m in (rec.get("models") or [])}
    pk = {re.split(r"[ :(/,]", re.sub(r"^(GWF|GWT|GWE|PRT|CHF|OLF)6?[-: ]+", "", str(p).upper()))[0].rstrip("6")
          for p in (rec.get("packages") or [])}
    ms |= pk & {"GWT", "GWE", "PRT", "CHF", "OLF"}
    if ms & {"CHF", "OLF"}:
        return "Surface water flow"
    if "GWE" in ms:
        return "Heat transport"
    if "BUY" in pk:
        return "Variable density flow"
    if "PRT" in ms:
        return "Particle tracking"
    if "GWT" in ms:
        return "Solute transport"
    if "CSUB" in pk:
        return "Land subsidence"
    if pk & {"SFR", "LAK", "UZF", "MVR", "MAW"}:
        return "Wells, streams, lakes, unsaturated zone"
    return "Groundwater flow"


def records(s):
    S = P.set_dir(s)
    return [json.loads(x) for x in (S / "tasks.jsonl").read_text().splitlines() if x.strip()]


def one(job):
    s, m, cond, rec, key = job
    R = P.runs_dir(s)
    c = f"{m}_{cond}"
    meta, ws = R / "_meta" / c / rec["id"], R / c / rec["id"]
    row = {"set": P.SETS[s], "problem": rec["id"], "part": part(s, rec), "tier": TIER.get(rec.get("tier"), rec.get("tier")),
           "class": klass(rec), "llm": LLM[m], "condition": CONDITIONS[cond][0], "condition_id": cond}
    if not VA.valid(meta):
        return {**row, "status": "NOT_RUN"}
    g = G.grade_task(rec, key, ws, meta)
    values = {}
    for name in rec["keys"]:
        d = (g.get("keys") or {}).get(name) or {}
        tol = d.get("tol") or rec["tol"].get(name)
        e = d.get("err")
        values[name] = {"reported": d.get("got"), "reference": d.get("ref"), "tolerance": tol,
                        "error_over_tolerance": None if e is None or tol is None else round(float(e) / float(tol[1]), 4),
                        "within_tolerance": bool(d.get("pass"))}
    res, tm = PR.load(meta / "result.json", {}) or {}, PR.load(meta / "time.json", {}) or {}
    gd = meta / "cfg" / "gate_calls"
    calls = [PR.parse_call(d) for d in sorted(gd.glob("call*"))] if gd.is_dir() else []
    return {**row, "status": g["status"], "values": values, "simulation_ran": g.get("mf6_ran"),
            "values_read_from_output": g.get("reads_output"), "minutes": round((tm.get("seconds") or 0) / 60, 1),
            "cost_usd": round(res.get("total_cost_usd") or 0.0, 4), "turns": res.get("num_turns"),
            "final_check_calls": len(calls), "final_check_blocks": sum(c["rc"] == 2 for c in calls)}


def main(out: Path):
    out.mkdir(parents=True, exist_ok=True)
    jobs, index = [], []
    for s in SETS:
        key = json.loads((P.set_dir(s) / "key" / "answers.json").read_text())
        for rec in records(s):
            index.append((s, rec))
            for cond, (_name, llms) in CONDITIONS.items():
                for m in llms.split():
                    jobs.append((s, m, cond, rec, key[rec["id"]]))
    with ProcessPoolExecutor(8) as ex:
        rows = list(ex.map(one, jobs, chunksize=20))
    # problems on published models: the rows of the report of these runs (same grader, values already recorded)
    prec = {r["id"]: r for r in records("real")}
    for r in json.loads((ROOT / "results" / "real_pilot_runs.json").read_text()):
        m, arm = r["cond"].split("_real_")
        rec = prec[r["task"]]
        cond = "abl_full" if arm == "full" else "abl_bare"
        values = {}
        for name in rec["keys"]:
            d = (r.get("key_detail") or {}).get(name) or {}
            values[name] = {"reported": d.get("got"), "reference": d.get("ref"), "tolerance": rec["tol"].get(name),
                            "error_over_tolerance": d.get("err_over_tol"), "within_tolerance": bool(d.get("pass"))}
        rows.append({"set": P.SETS["real"], "problem": rec["id"], "part": "test", "tier": TIER["P"], "class": klass(rec),
                     "llm": LLM[m], "condition": CONDITIONS[cond][0], "condition_id": cond, "status": r["status"],
                     "values": values, "simulation_ran": r.get("mf6_ran"), "values_read_from_output": r.get("reads_output"),
                     "minutes": r.get("minutes"), "cost_usd": round(r.get("cost") or 0.0, 4), "turns": r.get("turns"),
                     "final_check_calls": r.get("hook_calls"), "final_check_blocks": r.get("blocks")})
    for rec in prec.values():
        index.append(("real", rec))
    (out / "runs.jsonl").write_text("".join(json.dumps(r) + "\n" for r in rows))
    with open(out / "problems.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["problem", "folder", "part", "tier", "class", "model_types", "packages", "requested_values"])
        for s, rec in index:
            w.writerow([rec["id"], f"tasks/{P.SETS[s]}", part(s, rec), TIER.get(rec.get("tier"), rec.get("tier")), klass(rec),
                        " ".join(map(str, rec.get("models") or [])), " ".join(map(str, rec.get("packages") or [])), len(rec["keys"])])
    # totals that the paper reports, as a check of the table
    test = [r for r in rows if r["part"] == "test" and r["status"] not in ("NOT_RUN", "EXCLUDED")]
    for cond in ("abl_full", "abl_bare"):
        sel = [r for r in test if r["condition_id"] == cond]
        print(f"{CONDITIONS[cond][0]}: {sum(r['status'] == 'CORRECT' for r in sel)} of {len(sel)} runs on the test problems")
    orig = [r for r in test if r["set"] != P.SETS["real"]]
    for m in ("Sonnet 5.5", "Haiku 5.5"):
        print(m, "on the 164 original test problems:", {c: sum(r["status"] == "CORRECT" for r in orig if r["llm"] == m and r["condition_id"] == c)
                                                        for c in ("abl_bare", "abl_nohook", "abl_barecheck", "abl_full")})
    print(f"{len(rows)} rows, {len(index)} problems, parts: "
          f"{sum(part(s, r) == 'development' for s, r in index)} development and {sum(part(s, r) == 'test' for s, r in index)} test; "
          f"statuses: { {st: sum(r['status'] == st for r in rows) for st in sorted({r['status'] for r in rows})} }")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
