"""Progress and health of the v2.7.1 campaign (counts only; no task content). Plan: docs/CAMPAIGN_V271.md.

    python harness/progress_v271.py

Per model and group: runs finished / planned, error results, runs whose transcript names a Claude Code build other
than the pinned one, and cost so far (development and held-out totals apart).
"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path("/opt/agentflopy")
PIN = "2.1.296"
MODELS = ["opus", "sonnet55", "haiku55"]
# group, runs folder, task count, role
GROUPS = [("bench3_nh", "bench3_runs", 133, "dev"), ("bench5_dev", "bench5_runs", 14, "dev"),
          ("expert_nh", "expert_runs", 24, "held-out"), ("bench4_nh", "bench4_runs", 60, "held-out"),
          ("bench5", "bench5_runs", 80, "held-out")]
_VER = re.compile(r'"version"\s*:\s*"([0-9.]+)"')


def split_ids(folder):
    """bench5_runs holds both the dev (14) and the test (80) tasks; tell them apart by the benchmark's split file."""
    if folder != "bench5_runs":
        return None
    sys.path.insert(0, str(ROOT / "Agent-FloPy-bench/harness"))
    import paths as P
    recs = [json.loads(x) for x in (P.set_dir("bench5") / "tasks.jsonl").read_text().splitlines() if x.strip()]
    return {s: {r["id"] for r in recs if r["split"] == s} for s in ("dev", "test")}


def builds(meta_run):
    seen = set()
    for f in (meta_run / "cfg/projects").rglob("*.jsonl"):
        with open(f, errors="replace") as fh:
            for line in fh:
                m = _VER.search(line)
                if m:
                    seen.add(m.group(1))
                    break
    return seen


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    ids = split_ids("bench5_runs")
    tot = {}
    print(f"{'condition':16s} {'group':11s} {'done':>8s} {'err':>4s} {'build':>6s} {'cost $':>8s}")
    for m in MODELS:
        cond = f"{m}_v271"
        for grp, folder, n, role in GROUPS:
            meta = ROOT / folder / "_meta" / cond
            runs = sorted(p for p in meta.glob("*") if p.is_dir()) if meta.is_dir() else []
            if folder == "bench5_runs":
                keep = ids["dev" if grp == "bench5_dev" else "test"]
                runs = [p for p in runs if p.name in keep]
            done = [p for p in runs if (p / "result.json").is_file()       # a question round's 2nd session has ended
                    and (not (p / "questions.json").exists() or (p / "result_round1.json").exists())]
            err = cost = other = 0
            for p in done:
                try:
                    d = json.loads((p / "result.json").read_text())
                except Exception:
                    err += 1
                    continue
                err += bool(d.get("is_error"))
                cost += d.get("total_cost_usd") or 0
                b = builds(p)
                other += bool(b - {PIN}) or not b       # another build, or none found
            print(f"{cond:16s} {grp:11s} {len(done):4d}/{n:<3d} {err:4d} {other:6d} {cost:8.2f}")
            t = tot.setdefault((m, role), [0, 0, 0, 0.0])
            t[0] += len(done); t[1] += n; t[2] += err; t[3] += cost
    print()
    for (m, role), (d, n, e, c) in tot.items():
        print(f"{m:9s} {role:9s} {d:4d}/{n:<3d} errors {e:3d}  ${c:8.2f}")
    print(f"total ${sum(t[3] for t in tot.values()):.2f}")


if __name__ == "__main__":
    main()
