"""Groundwater-modelling view of the results (aggregates only; no task ids, texts or key values are written).

    python paper/scripts/collect_capability.py   ->  paper/data/capability.json

Full agent against the bare LLM (ablation arms 1 and 4, first runs, corrected keys), three LLMs, the 311 generated tasks.
  by_class   correct runs by groundwater problem class (class from the task's model types and packages)
  status     how runs end (CORRECT / WRONG / MISSING / NO_MF6 / NO_OUTPUT_READ)
  accuracy   size of the error of every requested value, in units of its tolerance
  traps      share of failed runs among the tasks that carry a silent trap of a given kind
Scopes: "test" = the 181 test problems (164 held-out generated problems + 17 problems on published USGS models, runs of
results/real_pilot_runs.json), "held-out" = the 164 generated ones alone, "all" = every counted problem.
The trap block exists only where the problem records list traps (generated problems).
"""
import collections
import json
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "harness"))
import grade as G  # noqa: E402
import paths as P  # noqa: E402

MODELS = ["opus", "sonnet55", "haiku55"]
ARMS = {"full": "abl_full", "bare": "abl_bare"}
SETS = ["bench3", "expert", "bench4", "bench5"]
CLASSES = ["Groundwater flow", "Multi-aquifer wells", "Streams, lakes, unsaturated zone", "Land subsidence",
           "Solute transport", "Particle tracking", "Density-dependent flow", "Heat transport", "Surface-water flow"]
BINS = [0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0]


def role(s, rec):
    return "held-out" if s in ("expert", "bench4") or (s == "bench5" and rec.get("split") != "dev") else "development"


def klass(rec):
    ms = {str(m).upper().rstrip("6") for m in (rec.get("models") or [])}
    pk = {re.split(r"[ :(/,]", re.sub(r"^(GWF|GWT|GWE|PRT|CHF|OLF)6?[-: ]+", "", str(p).upper()))[0].rstrip("6")
          for p in (rec.get("packages") or [])}
    ms |= pk & {"GWT", "GWE", "PRT", "CHF", "OLF"}
    if ms & {"CHF", "OLF"}:
        return "Surface-water flow"
    if "GWE" in ms:
        return "Heat transport"
    if "BUY" in pk:
        return "Density-dependent flow"
    if "PRT" in ms:
        return "Particle tracking"
    if "GWT" in ms:
        return "Solute transport"
    if "CSUB" in pk:
        return "Land subsidence"
    if pk & {"SFR", "LAK", "UZF", "MVR"}:
        return "Streams, lakes, unsaturated zone"
    if "MAW" in pk:
        return "Multi-aquifer wells"
    return "Groundwater flow"


def main():
    jobs = []
    for s in SETS:
        S, R = P.set_dir(s), P.runs_dir(s)
        recs = [json.loads(x) for x in (S / "tasks.jsonl").read_text().splitlines() if x.strip()]
        key = json.loads((S / "key" / "answers.json").read_text())
        for m in MODELS:
            for arm, suffix in ARMS.items():
                c = f"{m}_{suffix}"
                for rec in recs:
                    jobs.append((s, m, arm, rec, key[rec["id"]], R / c / rec["id"], R / "_meta" / c / rec["id"]))

    def one(j):
        s, m, arm, rec, k, ws, meta = j
        if not (meta / "result.json").exists():
            return f"{s}:{rec['id']}", s, rec, m, arm, "NOT_RUN", []
        g = G.grade_task(rec, k, ws, meta)
        errs = []
        for name in rec["keys"]:
            d = (g.get("keys") or {}).get(name) or {}
            e, tol = d.get("err"), d.get("tol") or rec["tol"].get(name)
            errs.append(None if e is None or tol is None else float(e) / float(tol[1]))
        return f"{s}:{rec['id']}", s, rec, m, arm, g["status"], errs

    tasks = collections.defaultdict(dict)
    meta = {}
    with ThreadPoolExecutor(8) as ex:
        for t, s, rec, m, arm, st, errs in ex.map(one, jobs):
            tasks[t][(m, arm)] = (st, errs)
            meta[t] = (role(s, rec), klass(rec), set(rec.get("trap_types") or []), len(rec["keys"]))
    # problems on published models: statuses and per-key errors as recorded by the pilot report
    prec = {json.loads(x)["id"]: json.loads(x) for x in (ROOT / "tasks" / "published_models" / "tasks.jsonl").read_text().splitlines() if x.strip()}
    for r in json.loads((ROOT / "results" / "real_pilot_runs.json").read_text()):
        m, arm = r["cond"].split("_real_")
        rec = prec[r["task"]]
        kd = r.get("key_detail") or {}
        errs = [(kd.get(k) or {}).get("err_over_tol") for k in rec["keys"]]
        t = f"real:{r['task']}"
        tasks[t][(m, arm)] = (r["status"], errs)
        meta[t] = ("published", klass(rec), set(), len(rec["keys"]))
    ok = {t: v for t, v in tasks.items() if len(v) == 6 and not any(x[0] in ("EXCLUDED", "NOT_RUN") for x in v.values())}
    tiers = {}
    for s_ in SETS:
        for x in (P.set_dir(s_) / "tasks.jsonl").read_text().splitlines():
            if x.strip():
                tiers[f"{s_}:{json.loads(x)['id']}"] = json.loads(x)["tier"]
    tiers.update({f"real:{k}": "P" for k in prec})
    out = {}
    for scope in ("test", "held-out", "all"):
        sel = [t for t in ok if scope == "all" or meta[t][0] == "held-out" or (scope == "test" and meta[t][0] == "published")]
        by_class = {}
        for c in CLASSES:
            ts = [t for t in sel if meta[t][1] == c]
            row = {"tasks": len(ts)}
            for arm in ARMS:
                row[arm] = sum(ok[t][(m, arm)][0] == "CORRECT" for t in ts for m in MODELS)
                for m in MODELS:
                    row[f"{arm}_{m}"] = sum(ok[t][(m, arm)][0] == "CORRECT" for t in ts)
            by_class[c] = row
        status = {arm: dict(collections.Counter(ok[t][(m, arm)][0] for t in sel for m in MODELS)) for arm in ARMS}
        acc = {}
        for arm in ARMS:
            e = [x for t in sel for m in MODELS for x in ok[t][(m, arm)][1]]
            n = sum(meta[t][3] for t in sel) * len(MODELS)
            have = np.array([x for x in e if x is not None and np.isfinite(x)])
            acc[arm] = {"values_requested": n, "values_delivered": int(have.size),
                        "share_within": {str(b): round(float((have <= b).sum()) / n, 4) for b in BINS},
                        "ecdf_x": [round(float(x), 4) for x in np.logspace(-3, 2, 61)],
                        "ecdf_y": [round(float((have <= x).sum()) / n, 4) for x in np.logspace(-3, 2, 61)],
                        "median_err_over_tol_delivered": round(float(np.median(have)), 4) if have.size else None,
                        "median_err_over_tol_of_wrong": round(float(np.median(have[have > 1])), 2) if (have > 1).any() else None,
                        "values_outside_tolerance": int((have > 1).sum()), "values_missing": int(n - have.size)}
        traps = {}
        kinds = collections.Counter(k for t in sel for k in meta[t][2])
        for k, _ in kinds.most_common(12):
            ts = [t for t in sel if k in meta[t][2]]
            traps[k] = {"tasks": len(ts), **{arm: sum(ok[t][(m, arm)][0] != "CORRECT" for t in ts for m in MODELS) for arm in ARMS}}
        ts = [t for t in sel if not meta[t][2]]
        traps["(no trap listed)"] = {"tasks": len(ts), **{arm: sum(ok[t][(m, arm)][0] != "CORRECT" for t in ts for m in MODELS) for arm in ARMS}}
        from math import comb

        def exact_p(k, n):
            return 1.0 if n == 0 else min(1.0, 2 * sum(comb(n, i) for i in range(0, min(k, n - k) + 1)) / 2 ** n)
        paired = {}
        for m in MODELS:
            a_ = sum(ok[t][(m, "full")][0] == "CORRECT" for t in sel)
            b_ = sum(ok[t][(m, "bare")][0] == "CORRECT" for t in sel)
            oa = sum(ok[t][(m, "full")][0] == "CORRECT" and ok[t][(m, "bare")][0] != "CORRECT" for t in sel)
            ob = sum(ok[t][(m, "full")][0] != "CORRECT" and ok[t][(m, "bare")][0] == "CORRECT" for t in sel)
            paired[m] = {"agent": a_, "bare": b_, "only_agent": oa, "only_bare": ob, "p": exact_p(oa, oa + ob)}
        sa = {t: sum(ok[t][(m, "full")][0] == "CORRECT" for m in MODELS) for t in sel}
        sb = {t: sum(ok[t][(m, "bare")][0] == "CORRECT" for m in MODELS) for t in sel}
        up, down = sum(sa[t] > sb[t] for t in sel), sum(sa[t] < sb[t] for t in sel)
        pooled = {"agent": sum(sa.values()), "bare": sum(sb.values()), "runs": 3 * len(sel), "tasks_agent_better": up,
                  "tasks_bare_better": down, "tasks_equal": len(sel) - up - down, "p": exact_p(up, up + down),
                  "all_three_agent": sum(v == 3 for v in sa.values()), "all_three_bare": sum(v == 3 for v in sb.values())}
        by_tier = {}
        for tier in ("S", "E", "M", "H", "X", "P"):
            ts = [t for t in sel if tiers.get(t) == tier]
            if ts:
                by_tier[tier] = {"tasks": len(ts), "full": sum(sa[t] for t in ts), "bare": sum(sb[t] for t in ts)}
        out[scope] = {"tasks": len(sel), "paired": paired, "pooled": pooled, "by_tier": by_tier, "by_class": by_class,
                      "status": status, "accuracy": acc, "traps": traps}
    (ROOT / "paper" / "data" / "capability.json").write_text(json.dumps(out, indent=1))
    for scope, v in out.items():
        print(scope, v["tasks"], "tasks")
        for c, r in v["by_class"].items():
            print(f"   {c:34s} n={r['tasks']:3d}  agent {r['full']:3d}  bare {r['bare']:3d}  of {3 * r['tasks']}")
        print("   paired", {m: (r["agent"], r["bare"], r["only_agent"], r["only_bare"], round(r["p"], 4)) for m, r in v["paired"].items()})
        print("   pooled", {k: (round(x, 12) if isinstance(x, float) else x) for k, x in v["pooled"].items()})
        print("   tiers", {k: (r["tasks"], r["full"], r["bare"]) for k, r in v["by_tier"].items()})
        print("   status", v["status"])
        for arm in ARMS:
            a = v["accuracy"][arm]
            print("   accuracy", arm, {k: a[k] for k in ("values_requested", "values_delivered", "values_outside_tolerance", "values_missing", "median_err_over_tol_delivered", "median_err_over_tol_of_wrong")}, a["share_within"])
        print("   traps", {k: (r["tasks"], r["full"], r["bare"]) for k, r in v["traps"].items()})


if __name__ == "__main__":
    main()
