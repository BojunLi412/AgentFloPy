"""Report of the ablation study of agent v2.7.1 (docs/ABLATION_PLAN.md, "Analysis (fixed now)" and the 2026-11-10
section on the corrected keys). Held-out (164) and development (147) tasks are always in separate tables; for the
held-out tasks only aggregate counts are written (no task ids, no task content).

    python harness/ablation_report.py [--out results/ablation] [--workers 4] [--allow-partial]

Writes <out>.md (tables) and <out>_dev_runs.json (per-run detail, development tasks only).

Measures (per run, harness/grade.py):
  right             CORRECT against the keys as they stand (corrected 2026-11-10; EXCLUDED runs are not counted)
  right, original   CORRECT against the keys as they were before the correction (docs/reviews/correction_2026-11-10/
                    backup_keys/): the measure fixed before the runs
Comparisons: each arm against the full arm (run 1) on the tasks both have counted; exact two-sided sign test on the
discordant tasks; Holm over the 9 arm comparisons of Sonnet and Haiku pooled (each table separately); Opus rows and
per-model rows are shown with raw p. Noise bar: the tasks that flip between full run 1 and full run 1b (Sonnet and
Haiku). An arm's effect is read as real only if its Holm p < 0.05 AND its net change is larger than that flip count
on the same models.
Blocks: a Stop-hook (or relay) call with exit code 2; its effect is the answer.json just before the call against the
one before the next call (or at the end), graded on the keys alone (as harness/report_v271.py). A "false alarm" is a
block on an answer that was already right. Offline no-hook counterfactual: the answer.json at the first hook call
(harness/offline_ablation_v271.py). Reminder: WS/.time_reminder.json records that the 75-minute reminder was given.
"""
import argparse
import json
import math
import statistics
import sys
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402
import pilot_v26_report as PR  # noqa: E402
import report_v271 as R  # noqa: E402
import verify_ablation as VA  # noqa: E402

BACKUP = R.P.ROOT / "docs" / "reviews" / "correction_2026-11-10" / "backup_keys"
ORIG_KEYS = {"bench3": BACKUP / "development_133_answers.json", "bench4": BACKUP / "heldout_general_60_answers.json"}
RESUME = datetime(2026, 11, 10, 15, 0).timestamp()          # local time of the cluster (EST)
NAMES = {"opus": "Opus 5.5", "sonnet55": "Sonnet 5.5", "haiku55": "Haiku 5.5"}
# suffix, label, models (docs/ABLATION_PLAN.md, Arms)
ARMS = [("abl_full", "1 full", "opus sonnet55 haiku55"), ("abl_full2", "1b full, second run", "sonnet55 haiku55"),
        ("abl_nohook", "2 no finish check", "sonnet55 haiku55"),
        ("abl_barecheck", "3 bare + finish check", "opus sonnet55 haiku55"),
        ("abl_bare", "4 bare", "opus sonnet55 haiku55"), ("abl_noest", "5 no estimator", "sonnet55 haiku55"),
        ("abl_nostat", "6 no statements", "sonnet55 haiku55"),
        ("abl_nophys", "7 no physics / placement", "sonnet55 haiku55"),
        ("abl_noconv", "8 no convergence reruns", "sonnet55 haiku55"),
        ("abl_noreq", "9 no request trace", "sonnet55 haiku55"), ("abl_noskill", "10 no skill text", "sonnet55 haiku55")]
COMPARED = [a for a in ARMS if a[0] not in ("abl_full", "abl_full2")]      # the 9 comparisons
SETS = [("held-out", R.HELD), ("development", R.DEV)]

_T = {}


def tasks():
    if not _T:
        orig = {p: json.loads(f.read_text()) for p, f in ORIG_KEYS.items()}
        for title, parts in SETS:
            for k, (rec, key, root) in R.load_tasks(parts).items():
                okey = orig.get(k[0], {}).get(rec["id"], key)
                _T[k] = (title, rec, key, okey if okey != key else key, root)
    return _T


def one(job):
    cond, k = job
    title, rec, key, okey, root = tasks()[k]
    meta, ws = root / "_meta" / cond / rec["id"], root / cond / rec["id"]
    base = {"cond": cond, "set": title, "part": k[0], "task": rec["id"], "tier": rec.get("tier")}
    if not VA.valid(meta):
        return {**base, "done": False}
    res, tm = PR.load(meta / "result.json", {}) or {}, PR.load(meta / "time.json", {}) or {}
    st = G.grade_task(rec, key, ws, meta)["status"]
    so = st if okey is key else G.grade_task(rec, okey, ws, meta)["status"]
    gd = meta / "cfg" / "gate_calls"
    calls = [PR.parse_call(d) for d in sorted(gd.glob("call*"))] if gd.is_dir() else []
    blocks = []
    for i, c in enumerate(calls):
        if c["rc"] != 2:
            continue
        nxt = calls[i + 1]["snapshot"] if i + 1 < len(calls) else ws
        blocks.append({"estimate_only": bool(c["fails"]) and all(PR.cat_of(f) == "estimate" for f in c["fails"])
                       and all(str(x).startswith("estimate") for x in c["keys"]),
                       "before": R.graded(rec, key, PR.load(c["snapshot"] / "answer.json")),
                       "after": R.graded(rec, key, PR.load(nxt / "answer.json"))})
    minutes = (tm.get("seconds") or 0) / 60
    msg = str(res.get("result") or "") + str(res.get("error") or "")
    timeout = minutes >= 119.9 or "TIMEOUT" in msg
    last = calls[-1] if calls else None
    ending = ("time limit" if timeout else "no hook call" if not last else
              "validated" if last["verdict"] == "PASS" and last["rc"] == 0 else
              "released" if last["released"] else "other")
    est = PR.load(ws / ".finish_gate_estimates.json", {}) or {}
    rem = PR.load(ws / ".time_reminder.json", {}) or {}
    return {**base, "done": True, "status": st, "status_orig": so, "minutes": round(minutes, 1),
            "cost": res.get("total_cost_usd") or 0.0, "turns": res.get("num_turns"),
            "estimator_cost": sum(v.get("cost_usd") or 0 for v in est.values() if isinstance(v, dict)) if isinstance(est, dict) else 0.0,
            "error_other": bool(res.get("is_error")) and not timeout, "timeout": timeout, "hook_calls": len(calls),
            "first_call_pass": bool(calls) and calls[0]["verdict"] == "PASS", "blocks": blocks, "ending": ending,
            "no_hook_cf": R.graded(rec, key, PR.load(calls[0]["snapshot"] / "answer.json")) if calls else st == "CORRECT",
            "reminded": isinstance(rem, dict) and any(isinstance(v, dict) and v.get("reminded") for v in rem.values()),
            "after_resume": (meta / "result.json").stat().st_mtime >= RESUME}


# ---------------------------------------------------------------- statistics

def sign_p(a: int, b: int) -> float:
    n = a + b
    if n == 0:
        return 1.0
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(min(a, b) + 1)) / 2 ** n)


def holm(ps: list) -> list:
    order = sorted(range(len(ps)), key=lambda i: ps[i])
    out, run = [0.0] * len(ps), 0.0
    for r, i in enumerate(order):
        run = max(run, min(1.0, (len(ps) - r) * ps[i]))
        out[i] = run
    return out


def fmt_p(p: float) -> str:
    return "<0.001" if p < 0.001 else f"{p:.3f}"


def counted(r, which="status"):
    return r and r["done"] and r[which] != "EXCLUDED"


def ok(r, which="status"):
    return r[which] == "CORRECT"


def paired(D, m, a, b, keys, which="status"):
    """(n tasks, right a, right b, a only, b only) over tasks both conditions have counted."""
    n = ra = rb = ao = bo = 0
    for k in keys:
        x, y = D.get((f"{m}_{a}", k)), D.get((f"{m}_{b}", k))
        if not (counted(x, which) and counted(y, which)):
            continue
        n += 1
        p, q = ok(x, which), ok(y, which)
        ra, rb, ao, bo = ra + p, rb + q, ao + (p and not q), bo + (q and not p)
    return n, ra, rb, ao, bo


# ---------------------------------------------------------------- tables

def arm_rows(D, keys, which="status"):
    L = ["| arm | " + " | ".join(NAMES[m] for m in NAMES) + " |", "|---|---|---|---|"]
    for suf, lab, models in ARMS:
        cells = []
        for m in NAMES:
            if m not in models.split():
                cells.append("-")
                continue
            rs = [D.get((f"{m}_{suf}", k)) for k in keys]
            c = [r for r in rs if counted(r, which)]
            done = sum(1 for r in rs if r and r["done"])
            cells.append(f"{sum(ok(r, which) for r in c)}/{len(c)}" + ("" if done == len(keys) else f" ({done}/{len(keys)} runs)"))
        L.append(f"| {lab} | " + " | ".join(cells) + " |")
    return L


def comparison_rows(D, keys, which="status"):
    noise = {m: paired(D, m, "abl_full", "abl_full2", keys, which) for m in ("sonnet55", "haiku55")}
    flips = {m: noise[m][3] + noise[m][4] for m in noise}
    L = ["Noise bar (full run 1 vs full run 1b, same arm twice):", "",
         "| model | tasks | right run 1 | right run 1b | flips (1 only / 1b only) | flip rate | exact p |", "|---|---|---|---|---|---|---|"]
    for m, (n, ra, rb, ao, bo) in noise.items():
        L.append(f"| {NAMES[m]} | {n} | {ra} | {rb} | {ao + bo} ({ao} / {bo}) | {(ao + bo) / n:.1%} | {fmt_p(sign_p(ao, bo))} |" if n else f"| {NAMES[m]} | 0 | - | - | - | - | - |")
    fs = sum(flips.values())
    nn = sum(v[0] for v in noise.values())
    rate0 = fs / nn if nn else 0.0
    L += ["", "Each arm against the full arm (run 1). Discordant tasks: full only right / arm only right. Pooled = Sonnet + "
          "Haiku (task x model pairs); Holm over the 9 pooled comparisons; per-model p are raw.", "",
          "| arm | pooled: tasks | full right | arm right | net | discordant (full / arm) | flip rate vs full | p | Holm p | "
          "above noise bar | Sonnet net (p) | Haiku net (p) |", "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    rows, ps = [], []
    for suf, lab, models in COMPARED:
        per = {m: paired(D, m, "abl_full", suf, keys, which) for m in ("sonnet55", "haiku55")}
        n, ra, rb, ao, bo = (sum(v[i] for v in per.values()) for i in range(5))
        rows.append((lab, per, n, ra, rb, ao, bo))
        ps.append(sign_p(ao, bo))
    strict = []
    for (lab, per, n, ra, rb, ao, bo), p, hp in zip(rows, ps, holm(ps)):
        rate = (ao + bo) / n if n else 0.0
        real = "yes" if hp < 0.05 and rate > rate0 else "no"
        if hp < 0.05 and abs(rb - ra) > fs:
            strict.append(lab)
        pm = " | ".join(f"{per[m][2] - per[m][1]:+d} ({fmt_p(sign_p(per[m][3], per[m][4]))})" for m in ("sonnet55", "haiku55"))
        L.append(f"| {lab} | {n} | {ra} | {rb} | {rb - ra:+d} | {ao} / {bo} | {rate:.1%} | {fmt_p(p)} | {fmt_p(hp)} | {real} | {pm} |")
    L += ["", f"Noise bar: flip rate {rate0:.1%} ({fs} of {nn} task x model pairs; Sonnet {flips['sonnet55']}, Haiku "
          f"{flips['haiku55']}) between the two full runs. 'Above noise bar' = Holm p < 0.05 and the arm's flip rate against "
          "the full arm larger than that (the plan's rule, read as a comparison of rates). Under the stricter reading "
          f"(|net| larger than the {fs} flips themselves): {', '.join(strict) if strict else 'no arm'}.", "",
          "Opus (raw p; not in the Holm family):", "",
          "| arm | tasks | full right | arm right | net | discordant (full / arm) | p |", "|---|---|---|---|---|---|---|"]
    for suf, lab, _ in (a for a in COMPARED if "opus" in a[2].split()):
        n, ra, rb, ao, bo = paired(D, "opus", "abl_full", suf, keys, which)
        L.append(f"| {lab} | {n} | {ra} | {rb} | {rb - ra:+d} | {ao} / {bo} | {fmt_p(sign_p(ao, bo))} |")
    return L


def two_by_two(D, keys):
    L = ["| model | toolkit + check (full) | toolkit, no check | no toolkit, check (relay) | bare |", "|---|---|---|---|---|"]
    for m in NAMES:
        def cell(suf):
            c = [r for r in (D.get((f"{m}_{suf}", k)) for k in keys) if counted(r)]
            return f"{sum(ok(r) for r in c)}/{len(c)}" if c else "-"
        if m == "opus":       # no live Opus no-hook arm: the offline counterfactual of the full arm (plan, Arms)
            c = [r for r in (D.get(("opus_abl_full", k)) for k in keys) if counted(r)]
            nh = f"{sum(r['no_hook_cf'] for r in c)}/{len(c)} (offline)"
        else:
            nh = cell("abl_nohook")
        L.append(f"| {NAMES[m]} | {cell('abl_full')} | {nh} | {cell('abl_barecheck')} | {cell('abl_bare')} |")
    return L


def detail_rows(D, keys):
    L = ["| condition | runs | right | right, original keys | first call passed | blocked >= 1 | blocks | wrong -> right | "
         "right -> wrong | blocks on a right answer (false alarms) | released after 2 blocks (right at end) | time limit | "
         "other errors | median min | solver $/run | estimator $ | total $ | runs after resume |",
         "|---|" + "---|" * 17]
    for suf, lab, models in ARMS:
        for m in models.split():
            rs = [r for r in (D.get((f"{m}_{suf}", k)) for k in keys) if r and r["done"]]
            if not rs:
                continue
            c, co = [r for r in rs if counted(r)], [r for r in rs if counted(r, "status_orig")]
            bl = [b for r in rs for b in r["blocks"]]
            rel = [r for r in rs if r["ending"] == "released"]
            sc, ec = sum(r["cost"] for r in rs), sum(r["estimator_cost"] for r in rs)
            L.append(f"| {m}_{suf} | {len(rs)} | {sum(ok(r) for r in c)}/{len(c)} | {sum(ok(r, 'status_orig') for r in co)}/{len(co)} | "
                     f"{sum(r['first_call_pass'] for r in rs)} | {sum(bool(r['blocks']) for r in rs)} | {len(bl)} | "
                     f"{sum(not b['before'] and b['after'] for b in bl)} | {sum(b['before'] and not b['after'] for b in bl)} | "
                     f"{sum(b['before'] and b['after'] for b in bl)} | {len(rel)} ({sum(ok(r) for r in rel)}) | "
                     f"{sum(r['timeout'] for r in rs)} | {sum(r['error_other'] for r in rs)} | "
                     f"{statistics.median(r['minutes'] for r in rs):.1f} | {sc / len(rs):.2f} | {ec:.2f} | {sc + ec:.2f} | "
                     f"{sum(r['after_resume'] for r in rs)} |")
    return L


def offline_rows(D, keys):
    L = ["| condition | runs with a hook call | right (live) | right if stopped at the first hook call | hook: wrong -> right / "
         "right -> wrong | reminder given | of them at the time limit | of those right |", "|---|---|---|---|---|---|---|---|"]
    for suf, lab, models in ARMS:
        for m in models.split():
            rs = [r for r in (D.get((f"{m}_{suf}", k)) for k in keys) if counted(r)]
            if not rs:
                continue
            h = [r for r in rs if r["hook_calls"]]
            rm = [r for r in rs if r["reminded"]]
            rt = [r for r in rm if r["timeout"]]
            L.append(f"| {m}_{suf} | {len(h)} | {sum(ok(r) for r in rs)} | {sum(r['no_hook_cf'] for r in rs)} | "
                     f"{sum(ok(r) and not r['no_hook_cf'] for r in rs)} / {sum(r['no_hook_cf'] and not ok(r) for r in rs)} | "
                     f"{len(rm)} | {len(rt)} | {sum(ok(r) for r in rt)} |")
    return L


def summary_rows(D, sets, which="status"):
    """Question 1 of the plan: full agent against bare, per model, on each task set and on all 311 (raw exact p)."""
    L = ["| model | " + " | ".join(f"{t}: full / bare (discordant, p)" for t, _ in sets) + " |", "|---|" + "---|" * len(sets)]
    for m in NAMES:
        cells = []
        for _, keys in sets:
            n, ra, rb, ao, bo = paired(D, m, "abl_full", "abl_bare", keys, which)
            cells.append(f"{ra}/{n} vs {rb}/{n} ({ao} / {bo}, {fmt_p(sign_p(ao, bo))})")
        L.append(f"| {NAMES[m]} | " + " | ".join(cells) + " |")
    return L


def section(title, D, keys):
    n = len(keys)
    L = [f"### Right answers per arm ({n} tasks, keys as corrected 2026-11-10)", ""] + arm_rows(D, keys)
    L += ["", f"### Right answers per arm on the original keys (the measure fixed before the runs)", ""] + arm_rows(D, keys, "status_orig")
    L += ["", "### Toolkit x finish check (2x2, corrected keys)", ""] + two_by_two(D, keys)
    L += ["", "### Arm comparisons (corrected keys)", ""] + comparison_rows(D, keys)
    L += ["", "### Arm comparisons (original keys)", ""] + comparison_rows(D, keys, "status_orig")
    L += ["", "### Per condition: finish check, endings, time and cost", ""] + detail_rows(D, keys)
    L += ["", "### Offline: no-hook counterfactual and the 75-minute reminder (corrected keys)", ""] + offline_rows(D, keys)
    return L


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(R.P.ROOT / "results" / "ablation"))
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--allow-partial", action="store_true", help="write the report although runs are missing")
    a = ap.parse_args()
    T = tasks()
    conds = [f"{m}_{suf}" for suf, _, models in ARMS for m in models.split()]
    jobs = [(c, k) for c in conds for k in T]
    with ProcessPoolExecutor(a.workers) as ex:
        D = {(r["cond"], (r["part"], r["task"])): r for r in ex.map(one, jobs, chunksize=32)}
    missing = sum(not r["done"] for r in D.values())
    if missing and not a.allow_partial:
        print(f"{missing} of {len(D)} runs have no valid result; rerun with --allow-partial for a partial report")
        return 1
    held = [k for k, v in T.items() if v[0] == "held-out"]
    dev = [k for k, v in T.items() if v[0] == "development"]
    after = sum(r["done"] and r["after_resume"] for r in D.values())
    L = [f"# Ablation study of agent v2.7.1: {len(conds)} conditions on {len(T)} tasks", "",
         "Plan and rules: docs/ABLATION_PLAN.md (fixed before the runs). One run per task and condition (two for the full "
         "arm of Sonnet and Haiku). Claude Code 2.1.296, one harness and task header, 120 minutes per task.", "",
         f"The {len(held)} held-out tasks are the test; the {len(dev)} development tasks were used to build v2.7.1, so their "
         "tables are not an unbiased test. Held-out tables give aggregate counts only.", "",
         "Keys: the main tables use the keys as corrected on 2026-11-10 (nine development entries of the adjudication "
         "register and one held-out key; one development task is EXCLUDED as undetermined); the tables 'on the original "
         "keys' use the keys as they were before (docs/reviews/correction_2026-11-10/backup_keys/), the measure fixed "
         "before the runs. Nothing a solver saw was changed by the correction.", "",
         f"Runs made after the resume of 2026-11-10 15:00 (PACE outage 2026-11-02 to 11-10): {after} of {len(D) - missing} "
         "(per condition in the detail tables).", ""]
    if missing:
        L += [f"**Partial: {missing} of {len(D)} runs have no valid result yet.**", ""]
    sets = [("held-out", held), ("development", dev), ("all 311", held + dev)]
    L += ["## Summary: does the agent beat the bare model? (question 1; full arm vs bare, corrected keys)", ""]
    L += summary_rows(D, sets)
    L += ["", "The same on the original keys:", ""] + summary_rows(D, sets, "status_orig")
    L += ["", "Development tasks were used to build v2.7.1, so the development and all-311 columns favour the agent; "
          "the held-out column is the test. The 2x2 and the component arms are in Parts 1 and 2.", ""]
    L += [f"## Part 1. Held-out tasks ({len(held)}): the test", ""] + section("held-out", D, held)
    L += ["", f"## Part 2. Development tasks ({len(dev)}): not an unbiased test", ""] + section("development", D, dev)
    L += ["", "## Notes", "",
          "- The Opus cell 'toolkit, no check' is the offline counterfactual of the Opus full arm (no live Opus no-hook "
          "arm, as the plan fixed).",
          "- 'right if stopped at the first hook call' assumes the session would have ended at its first attempt; a live "
          "no-hook session could have done more or less (compare with arm 2, the live no-hook arm).",
          "- Arm 3's finish-check messages name toolkit tools that the bare solver does not have (plan, caveat of arm 3).",
          "- 'Blocks on a right answer' include procedural blocks (for example a statement file not yet written), not "
          "only checks that wrongly called a right model wrong.",
          "- A run cut off at 120 minutes is graded on the answer.json it left (harness/grade.py).",
          "- The study version v2.7.1 is not tuned on these results; a change they suggest becomes v2.8 and needs new "
          "held-out tasks to claim a gain."]
    txt = "\n".join(L) + "\n"
    Path(a.out + ".md").write_text(txt)
    Path(a.out + "_dev_runs.json").write_text(json.dumps(
        [r for r in D.values() if r["set"] == "development" and r["done"]], indent=1, default=str))
    print(txt)
    return 0


if __name__ == "__main__":
    sys.exit(main())
