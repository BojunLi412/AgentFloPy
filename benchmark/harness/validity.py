"""Agreement with the reference and validity after independent adjudication, for every run of a task set.

    python harness/validity.py --set bench3 [--conds opus_v25_nh,opus_bare_nh,...] [--list]

Agreement is the grade against the key as it stands (harness/grade.py); it never changes. Validity reads the register
of independent adjudications (docs/reviews/adjudications.json, rules in docs/VALIDITY.md):
  B2 several defensible readings  right if the answer matches the reference OR an accepted alternative
  B1 reference incorrect          right if the answer matches the adjudicated value (and not the old reference)
  C  undetermined                 the task is left out of the validity count
  D  grading artefact             per run ("runs": condition names): the answers are within tolerance but a file check
                                  of the grader failed for a recorded reason (e.g. MF6 ran normally but the solver
                                  deleted its run folders); that run counts as right in validity only
  pending, or not yet approved by the owner: validity = agreement
An entry applies only to runs that saw the request text it was decided for (sha1 of the request). The checks that
MF6 ran and that the answer was read from its output apply to both scores alike.
"""
import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402
import paths as P  # noqa: E402

REGISTER = P.ROOT / "docs" / "reviews" / "adjudications.json"


def register() -> dict:
    """{(set, task): [entries]}: a task can hold a reference entry (B1 / B2 / C) and per-run D entries."""
    reg = {}
    if REGISTER.exists():
        for e in json.loads(REGISTER.read_text())["entries"]:
            reg.setdefault((e["set"], e["task"]), []).append(e)
    return reg


def judge(set_name: str, rec: dict, key_entry: dict, ws: Path, meta: Path, reg: dict, cond=None) -> dict:
    """{"agreement": status, "validity": status or EXCLUDED, "class": register class or None}"""
    g = G.grade_task(rec, key_entry, ws, meta)
    out = {"agreement": g["status"], "validity": g["status"], "class": None}
    sha = G._request_sha1(meta)
    es = [e for e in reg.get((set_name, rec["id"]), []) if e["class"] != "pending" and e.get("approved_by_owner")
          and sha in e.get("applies_to_text_sha1", [])]
    if any(e["class"] == "D" and cond in e.get("runs", []) for e in es) and g["status"] in ("NO_MF6", "NO_OUTPUT_READ"):
        out["class"] = "D"
        out["validity"] = "CORRECT"
        g = {**g, "status": "CORRECT", "mf6_ran": True, "reads_output": True}
    e = next((e for e in es if e["class"] in ("B1", "B2", "C")), None)
    if not e:
        return out
    out["class"] = e["class"] if not out["class"] else out["class"] + "+" + e["class"]
    if e["class"] == "C":
        out["validity"] = "EXCLUDED"
        return out
    if g["status"] in ("MISSING", "NO_MF6", "NO_OUTPUT_READ") or not g.get("keys"):
        return out
    try:
        ans = json.loads((ws / "answer.json").read_text())
    except (OSError, json.JSONDecodeError):
        return out
    cands = [e["adjudicated_answer"]] if e["class"] == "B1" else [e["reference_answer"]] + [a["answer"] for a in e["accepted_alternatives"]]
    ok = any(G._grade_keys(rec, ans, {**key_entry["answer"], **c})[0] for c in cands)
    out["validity"] = "CORRECT" if ok and g.get("mf6_ran") and g.get("reads_output") else ("WRONG" if not ok else g["status"])
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", default="bench3")
    ap.add_argument("--conds", default="opus_v25_nh,opus_bare_nh,sonnet55_v25_nh,sonnet55_bare_nh,haiku55_v25_nh,haiku55_bare_nh")
    ap.add_argument("--list", action="store_true")
    a = ap.parse_args()
    S, R, reg = P.set_dir(a.set), P.runs_dir(a.set), register()
    recs = [json.loads(x) for x in (S / "tasks.jsonl").read_text().splitlines() if x.strip()]
    key = json.loads((S / "key" / "answers.json").read_text())
    mine = [e for k, es in reg.items() if k[0] == a.set for e in es]
    print(f"register: {len(mine)} entries for {a.set} ({', '.join(e['task'] + ' ' + e['class'] for e in mine)})")
    print("condition | agreement right | validity right of counted | runs reclassified")
    for c in a.conds.split(","):
        agree = valid = counted = 0
        moved = []
        for r in recs:
            meta = R / "_meta" / c / r["id"]
            if not (meta / "result.json").exists():
                continue
            j = judge(a.set, r, key[r["id"]], R / c / r["id"], meta, reg, c)
            agree += j["agreement"] == "CORRECT"
            if j["validity"] != "EXCLUDED":
                counted += 1
                valid += j["validity"] == "CORRECT"
            if j["validity"] != j["agreement"]:
                moved.append(f"{r['id']} {j['agreement']}->{j['validity']}")
        print(f"{c:18s} | {agree:4d} | {valid:4d} of {counted} | {', '.join(moved) or '-'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
