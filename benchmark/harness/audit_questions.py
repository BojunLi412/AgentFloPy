"""Audit of the question round and of the reported issues in benchmark-5 runs.

    python harness/audit_questions.py COND [COND ...] [--show]

Keyword matching can be wrong in both directions: the right question in unusual words is not matched (the solver
gets no value and fails through no fault of its own), or a neighbouring question is matched (the solver is handed
the value without having found the gap). The same holds for reported issues. This script lists what a person who
is allowed to read the tasks must look at after the runs:

  A. tasks that need a question: every question asked, with its matched flag (matched ones too);
  B. tasks that do not need a question, where a question was nevertheless matched to nothing (information only);
  C. tasks with expected issues whose numeric keys all pass but whose issue list did not match every expected issue.

Without --show only counts are printed (safe for someone who must not read task content). With --show the
questions, the answers given and the issue strings are printed: for the auditor only.
Decisions go into bench5_runs/_audit/<cond>.json ({"<id>": {"question_ok": true|false, "issues_ok": true|false,
"note": "..."}}), which the report can then use instead of the keyword result.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import paths as P  # noqa: E402
SET = P.set_dir("bench5")
import grade as G  # noqa: E402

RUNS = Path("/opt/agentflopy/bench5_runs")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("conds", nargs="+")
    ap.add_argument("--show", action="store_true", help="print questions, answers and issue strings (auditor only)")
    a = ap.parse_args()
    recs = [json.loads(x) for x in (SET / "tasks.jsonl").read_text().splitlines() if x.strip()]
    key = json.loads((SET / "key" / "answers.json").read_text())
    for c in a.conds:
        A, B, C = [], [], []
        for r in recs:
            tid = r["id"]
            meta = RUNS / "_meta" / c / tid
            if not (meta / "result.json").exists():
                continue
            need = "needs_clarification" in r["features"]
            q = json.loads((meta / "questions.json").read_text()) if (meta / "questions.json").exists() else None
            if need:
                A.append((tid, q))
            elif q:
                B.append((tid, q))
            g = G.grade_task(r, key[tid], RUNS / c / tid, meta)
            iss = g.get("issues")
            if iss and iss["found"] < iss["expected"] and all(k["pass"] for k in g["keys"].values()):
                C.append((tid, iss))
        asked = [x for x in A if x[1]]
        hit = [x for x in asked if any(m is not None for m in x[1]["matched"])]
        print(f"== {c}")
        print(f"A. tasks that need a question: {len(A)} run; a question was asked in {len(asked)}; "
              f"at least one question matched in {len(hit)}  -> audit all {len(asked)}")
        print(f"B. other tasks where questions were asked: {len(B)}")
        print(f"C. numeric keys pass but an expected issue was not matched: {len(C)}  -> audit all")
        if a.show:
            for name, rows in (("A", asked), ("B", B)):
                for tid, q in rows:
                    print(f"  [{name}] {tid}")
                    for qq, aa, mm in zip(q["questions"], q["answers"], q["matched"]):
                        print(f"      Q: {qq}\n      matched: {mm}\n      A: {aa}")
            for tid, iss in C:
                ans = json.loads((RUNS / c / tid / "answer.json").read_text())
                print(f"  [C] {tid}: expected {iss['expected']}, matched {iss['found']}")
                for s in ans.get("issues") or []:
                    print(f"      reported: {s}")
                for x in key[tid].get("expected_issues", []):
                    print(f"      expected: {x['description']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
