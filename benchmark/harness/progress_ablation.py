"""Progress of the ablation study (docs/ABLATION_PLAN.md): per condition, runs finished of 311 (development 147,
held-out 164), error results, runs not on the pinned Claude Code build, cost so far. Counts only.

    python harness/progress_ablation.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import progress_v271 as P  # noqa: E402

ROWS = [("abl_full", "opus sonnet55 haiku55"), ("abl_full2", "sonnet55 haiku55"), ("abl_nohook", "sonnet55 haiku55"),
        ("abl_barecheck", "opus sonnet55 haiku55"), ("abl_bare", "opus sonnet55 haiku55"),
        ("abl_noest", "sonnet55 haiku55"), ("abl_nostat", "sonnet55 haiku55"), ("abl_nophys", "sonnet55 haiku55"),
        ("abl_noconv", "sonnet55 haiku55"), ("abl_noreq", "sonnet55 haiku55"), ("abl_noskill", "sonnet55 haiku55")]


def main() -> int:
    ids = P.split_ids("bench5_runs")
    tot_cost = tot_done = 0
    print(f"{'condition':24s} {'dev':>7s} {'held-out':>8s} {'err':>4s} {'build':>5s} {'cost $':>8s}")
    for suf, models in ROWS:
        for m in models.split():
            cond = f"{m}_{suf}"
            d = h = err = other = 0
            cost = 0.0
            for grp, folder, n, role in P.GROUPS:
                meta = P.ROOT / folder / "_meta" / cond
                runs = sorted(p for p in meta.glob("*") if p.is_dir()) if meta.is_dir() else []
                if folder == "bench5_runs":
                    runs = [p for p in runs if p.name in ids["dev" if grp == "bench5_dev" else "test"]]
                done = [p for p in runs if (p / "result.json").is_file()
                        and (not (p / "questions.json").exists() or (p / "result_round1.json").exists())]
                for p in done:
                    try:
                        r = json.loads((p / "result.json").read_text())
                    except Exception:
                        err += 1
                        continue
                    err += bool(r.get("is_error"))
                    cost += r.get("total_cost_usd") or 0
                    b = P.builds(p)
                    other += bool(b - {P.PIN}) or not b
                if role == "dev":
                    d += len(done)
                else:
                    h += len(done)
            tot_cost += cost
            tot_done += d + h
            print(f"{cond:24s} {d:3d}/147 {h:4d}/164 {err:4d} {other:5d} {cost:8.2f}")
    print(f"total: {tot_done} of {25 * 311} runs, ${tot_cost:.2f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
