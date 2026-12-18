"""Reference check, part 2: what do the independent solver runs say about every reference answer?

    python harness/refcheck_consensus.py [--sets bench3,expert,bench4,bench5,frontier] [--out FILE.json] [--list]

Every finished run on disk (a model that saw only the request and its input files) is an independent solve of the
task. For every task this counts
    support   runs whose answer.json agrees with the key on every key (the grader's tolerances; an accepted reading
              recorded in the key or in the adjudication register is counted separately as "alt")
              - all conditions, and the toolkit-free ones (conditions ending in _abl_bare) on their own: the bare arm
                has never seen the toolkit, whose development used the 133 development tasks
    rival     the largest group of runs that disagree with the key but agree with EACH OTHER on every key (same
              tolerances, taken around the group's centre run): its size, how many models and bare runs are in it,
              how far its centre is from the key in units of the tolerance, on how many keys; and whether the
              group's answer is one the builder recorded under ref/<id>/ as a trap run or a verification variant
              (then the shared wrong answer was foreseen and is explained; "-" = not found among the stored runs)
Flags (rule fixed before the numbers were looked at):
    RIVAL     a rival group of >= 3 runs from >= 2 different models
    NO_MATCH  no run at all agrees with the key
    THIN      agreeing bare runs come from fewer than 2 of the models
    OPUS_DISPUTES   the strongest solver does not back the key: fewer than half of the Opus runs with an answer agree
              with it, or the rival group holds >= 2 Opus runs (added after the first look: a rival group of the two
              smaller models alone is what a task built around a silent trap produces by design)
Only the key comparison is used here (not the grader's file checks: they say nothing about the reference).
The printed lines hold ids and counts, no answer values.
"""
from __future__ import annotations

import argparse
import collections
import json
import math
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402
import paths as P  # noqa: E402

COND = re.compile(r"^(opus|sonnet55|haiku55)_(v271|abl_\w+|bare|v25)$")


def conditions(s: str) -> list:
    R = P.runs_dir(s)
    return sorted(d.name for d in R.iterdir() if d.is_dir() and COND.match(d.name) and (R / "_meta" / d.name).is_dir())


def agree(a: dict, b: dict, rec: dict) -> bool:
    """Do two answers agree on every key, within the task's tolerance taken around b?"""
    for k in rec["keys"]:
        x, y = a.get(k), b.get(k)
        if y is None or x is None:
            if x is not y:
                return False
            continue
        if not all(isinstance(v, (int, float)) and not isinstance(v, bool) and math.isfinite(v) for v in (x, y)):
            return False
        kind, tol = rec["tol"][k]
        e = abs(x - y) / abs(y) if kind == "rel" and y != 0 else abs(x - y)
        if e > float(tol):
            return False
    return True


def dev_from_key(a: dict, key: dict, rec: dict) -> tuple:
    """(largest distance from the key in tolerances, number of keys outside the tolerance)"""
    worst, off = 0.0, 0
    for k in rec["keys"]:
        e = G.err_of(a.get(k), key.get(k), rec["tol"][k][0])
        f = math.inf if e is None else e / float(rec["tol"][k][1])
        worst = max(worst, f)
        off += f > 1.0
    return worst, off


def recorded_runs(ref_dir: Path, keys: list) -> list:
    """Answers of the builder's own non-reference runs stored under ref/<id>/ (trap runs, verification variants):
    every dict in a JSON file there that holds all the task's keys. [(kind, where, answer)], kind trap | variant."""
    out = []

    def walk(o, where):
        if isinstance(o, dict):
            if all(k in o for k in keys) and all(o[k] is None or (isinstance(o[k], (int, float)) and not isinstance(o[k], bool)) for k in keys):
                out.append(("trap" if "trap" in where.lower() else "variant", where, {k: o[k] for k in keys}))
            for k, v in o.items():
                walk(v, f"{where}/{str(k)[:60]}")
        elif isinstance(o, list):
            for i, v in enumerate(o[:300]):
                walk(v, f"{where}[{i}]")

    for f in ref_dir.rglob("*.json"):
        if f.parent == ref_dir and f.name in ("answer.json", "key_entry.json"):
            continue
        try:
            if f.stat().st_size < 3e6:
                walk(json.loads(f.read_text()), str(f.relative_to(ref_dir)))
        except (OSError, ValueError, RecursionError):
            pass
    return out


def register() -> dict:
    f = P.ROOT / "docs" / "reviews" / "adjudications.json"
    reg = collections.defaultdict(list)
    for e in json.loads(f.read_text())["entries"] if f.exists() else []:
        reg[(e["set"], e["task"])].append(e)
    return reg


def task_row(s: str, rec: dict, ref: dict, conds: list, reg: dict) -> dict:
    R = P.runs_dir(s)
    key = ref["answer"]
    alts = [{**key, **a["answer"]} for a in ref.get("alternative_answers") or []]
    classes = []
    for e in reg.get((s, rec["id"]), []):
        if e["class"] in ("B1", "B2", "C", "A"):
            classes.append(e["class"])
        if e["class"] == "B1":
            alts.append({**key, **e["adjudicated_answer"]})
        if e["class"] == "B2":
            alts += [{**key, **x["answer"]} for x in e.get("accepted_alternatives", [])]
    runs = []
    for c in conds:
        if not (R / "_meta" / c / rec["id"] / "result.json").exists():
            continue
        f = R / c / rec["id"] / "answer.json"
        try:
            ans = json.loads(f.read_text())
        except (OSError, json.JSONDecodeError):
            ans = None
        model = c.split("_")[0]
        bare = c.endswith("_abl_bare") or c.endswith("_bare")
        if not isinstance(ans, dict):
            runs.append({"cond": c, "model": model, "bare": bare, "state": "none"})
            continue
        ok = G._grade_keys(rec, ans, key)[0]
        alt = (not ok) and any(G._grade_keys(rec, ans, a)[0] for a in alts)
        runs.append({"cond": c, "model": model, "bare": bare, "state": "key" if ok else "alt" if alt else "other",
                     "ans": ans})
    sup = [r for r in runs if r["state"] == "key"]
    other = [r for r in runs if r["state"] in ("other", "alt")]
    best = []
    for c in other:
        grp = [r for r in other if agree(r["ans"], c["ans"], rec)]
        if (len(grp), len({r["model"] for r in grp})) > (len(best), len({r["model"] for r in best})):
            best = grp
            centre = c
    row = {"set": s, "id": rec["id"], "tier": rec.get("tier"), "split": rec.get("split"),
           "runs": len(runs), "no_answer": sum(r["state"] == "none" for r in runs),
           "match": len(sup), "match_models": sorted({r["model"] for r in sup}),
           "alt": sum(r["state"] == "alt" for r in runs),
           "bare_runs": sum(r["bare"] for r in runs), "bare_match": sum(r["bare"] for r in sup),
           "bare_match_models": sorted({r["model"] for r in sup if r["bare"]}),
           "opus_runs": sum(r["model"] == "opus" and r["state"] != "none" for r in runs),
           "opus_match": sum(r["model"] == "opus" for r in sup),
           "rival": len(best), "rival_models": sorted({r["model"] for r in best}),
           "rival_opus": sum(r["model"] == "opus" for r in best),
           "rival_bare": sum(r["bare"] for r in best), "rival_is_alt": bool(best) and all(r["state"] == "alt" for r in best),
           "register": classes}
    if best:
        w, off = dev_from_key(centre["ans"], key, rec)
        row["rival_tol_frac"] = None if math.isinf(w) else round(w, 2)
        row["rival_keys_off"] = f"{off}/{len(rec['keys'])}"
        rec_runs = [x for x in recorded_runs(P.set_dir(s) / "ref" / rec["id"], rec["keys"])
                    if not G._grade_keys(rec, x[2], key)[0] and agree(centre["ans"], x[2], rec)]
        kinds = {x[0] for x in rec_runs}
        row["rival_recorded_as"] = "trap" if "trap" in kinds else "variant" if kinds else None
        row["rival_recorded_where"] = sorted({x[1] for x in rec_runs})[:5]
    flags = []
    if row["rival"] >= 3 and len(row["rival_models"]) >= 2:
        flags.append("RIVAL")
    if row["match"] == 0:
        flags.append("NO_MATCH")
    if len(row["bare_match_models"]) < 2:
        flags.append("THIN")
    if row["rival_opus"] >= 2 or (row["opus_runs"] and row["opus_match"] * 2 < row["opus_runs"]):
        flags.append("OPUS_DISPUTES")
    row["flags"] = flags
    return row


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--sets", default="bench3,expert,bench4,bench5,frontier")
    ap.add_argument("--out", type=Path)
    ap.add_argument("--list", action="store_true", help="print one line per task flagged OPUS_DISPUTES or NO_MATCH")
    ap.add_argument("--all-flags", action="store_true", help="with --list: every flagged task")
    a = ap.parse_args()
    reg = register()
    rows = []
    for s in a.sets.split(","):
        S = P.set_dir(s)
        recs = [json.loads(x) for x in (S / "tasks.jsonl").read_text().splitlines() if x.strip()]
        key = json.loads((S / "key" / "answers.json").read_text())
        conds = conditions(s)
        mine = [task_row(s, r, key[r["id"]], conds, reg) for r in recs]
        rows += mine
        c = collections.Counter(f for r in mine for f in r["flags"])
        n = len(mine)
        print(f"{s:9s} {n:4d} tasks, {len(conds):2d} conditions, {sum(r['runs'] for r in mine):5d} runs | "
              f"key matched by bare runs of >= 2 models: {sum(len(r['bare_match_models']) >= 2 for r in mine):4d} | "
              f"RIVAL {c['RIVAL']}, NO_MATCH {c['NO_MATCH']}, THIN {c['THIN']}, OPUS_DISPUTES {c['OPUS_DISPUTES']}")
    if a.list:
        print("\nflagged tasks (set id tier split | match/runs [models] | bare match/runs [models] | rival size "
              "[models] bare, distance in tol, keys off | register)")
        for r in rows:
            if r["flags"] and (a.all_flags or "OPUS_DISPUTES" in r["flags"] or "NO_MATCH" in r["flags"]):
                print(f"{r['set']:9s} {r['id']:6s} {r['tier']} {str(r['split']):4s} | {r['match']:2d}/{r['runs']:2d} "
                      f"{','.join(m[0].upper() for m in r['match_models']) or '-':5s} Opus {r['opus_match']}/{r['opus_runs']} | "
                      f"{r['bare_match']}/{r['bare_runs']} {','.join(m[0].upper() for m in r['bare_match_models']) or '-':5s} | "
                      f"rival {r['rival']:2d} {','.join(m[0].upper() for m in r['rival_models']) or '-':5s} bare {r['rival_bare']} opus {r['rival_opus']} "
                      f"at {r.get('rival_tol_frac', '-')} tol, keys {r.get('rival_keys_off', '-')}"
                      f"{' (accepted reading)' if r['rival_is_alt'] else ''}, recorded as {r.get('rival_recorded_as') or '-'} | {','.join(r['register']) or '-'} | "
                      f"{' '.join(r['flags'])}")
    if a.out:
        a.out.parent.mkdir(parents=True, exist_ok=True)
        a.out.write_text(json.dumps(rows, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
