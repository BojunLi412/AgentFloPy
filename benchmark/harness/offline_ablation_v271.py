"""Offline ablation of the v2.7.1 campaign from its logged Stop-hook calls (no new runs). Counts only; held-out and
development apart; no task ids or content are printed.

    python harness/offline_ablation_v271.py

The Stop hook acts only when the session tries to end, so up to its first hook call a session is the same as one
without the hook. Counterfactual answers, graded by agreement (the key as it stands):
  full            the final answer (what the campaign scored)
  no hook         the answer.json in the workspace at the first hook call (no hook call: the final answer)
  no estimator    walk the hook calls in order; the first call that passes, or whose blocking items are all from
                  the estimator, ends the session: its answer (no such call: the final answer)
The full column is the grader's status (harness/grade.py: a run cut off at 120 minutes is graded on the answer.json
it left); the earlier answers are graded on their keys (MF6 ran and the answer was read from its output, as at the end).
Limits: "no hook" assumes the session would have stopped at its first attempt, as it did; the agent still reads
AGENTS.md step 8 (run the finish check yourself), which a live no-hook arm also would. "no estimator" keeps the
block count as it was (a later release after two blocks is not re-simulated), and where estimator items came with
other blocking items the block still happens and the agent is assumed to fix the same things: an upper bound.
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402
import pilot_v26_report as PR  # noqa: E402
import report_v271 as R  # noqa: E402


def counterfactuals(rec, key, root, cond):
    meta, ws = root / "_meta" / cond / rec["id"], root / cond / rec["id"]
    if not R.finished(meta):
        return None
    calls = [PR.parse_call(d) for d in sorted((meta / "cfg" / "gate_calls").glob("call*"))] \
        if (meta / "cfg" / "gate_calls").is_dir() else []
    final = G.grade_task(rec, key, ws, meta)["status"] == "CORRECT"      # as the campaign report scores it
    no_hook = R.graded(rec, key, PR.load(calls[0]["snapshot"] / "answer.json")) if calls else final
    no_est, decided = final, False
    for i, c in enumerate(calls):
        est_only = c["rc"] == 2 and c["fails"] and all(PR.cat_of(f) == "estimate" for f in c["fails"]) \
            and all(str(k).startswith("estimate") for k in c["keys"])
        if c["rc"] != 2 or est_only:
            no_est = R.graded(rec, key, PR.load(c["snapshot"] / "answer.json")) if est_only else final
            decided = bool(est_only)
            break
    return {"full": final, "no hook": no_hook, "no estimator": no_est, "estimator decided": decided}


def main() -> int:
    L = []
    for title, parts in (("Held-out tasks (164)", R.HELD), ("Development tasks (147)", R.DEV)):
        T = R.load_tasks(parts)
        L += [f"## {title}", "", "| model | runs | full | no hook | no estimator | hook: wrong->right / right->wrong | "
              "estimator: wrong->right / right->wrong | runs the estimator alone kept going |", "|---|---|---|---|---|---|---|---|"]
        for name, m in R.MODELS:
            cs = [x for x in (counterfactuals(r, key, root, f"{m}_v271") for (_, _), (r, key, root) in T.items()) if x]
            f = sum(c["full"] for c in cs)
            L.append(f"| {name} | {len(cs)} | {f} | {sum(c['no hook'] for c in cs)} | {sum(c['no estimator'] for c in cs)} | "
                     f"{sum(c['full'] and not c['no hook'] for c in cs)} / {sum(c['no hook'] and not c['full'] for c in cs)} | "
                     f"{sum(c['full'] and not c['no estimator'] for c in cs)} / {sum(c['no estimator'] and not c['full'] for c in cs)} | "
                     f"{sum(c['estimator decided'] for c in cs)} |")
        L.append("")
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    sys.exit(main())
