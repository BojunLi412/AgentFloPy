"""Isolation audit of the v2.7.1 campaign transcripts (patterns of harness/audit_bench5.py) over all four runs folders.

    python harness/audit_v271.py

Development runs: each flagged tool call is printed (160 characters). Held-out runs: only the flag, the tool and the
matched text (e.g. "pip install", a hidden folder's name), never the command around it, so no task content is shown.
"""
import json
import re
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import audit_bench5 as A  # noqa: E402
import report_v271 as R  # noqa: E402

B = Path("/opt/agentflopy")


def main() -> int:
    held = {(p, r["id"]) for p, (r, _, _) in ((k[0], v) for k, v in R.load_tasks(R.HELD).items())}
    for _, m in R.MODELS:
        cond = f"{m}_v271"
        for folder, part in (("bench3_runs", "bench3"), ("bench5_runs", "bench5"), ("expert_runs", "expert"),
                             ("bench4_runs", "bench4")):
            meta = B / folder / "_meta" / cond
            if not meta.is_dir():
                continue
            counts, lines = Counter(), []
            for td in sorted(p for p in meta.iterdir() if p.is_dir()):
                is_held = (part, td.name) in held
                peek = re.compile(A.PATTERNS["peek"].pattern.format(cond=re.escape(cond), tid=re.escape(td.name)))
                for f in (td / "cfg").rglob("*.jsonl"):
                    for name, inp in A.commands(f):
                        for key, pat in (("net", A.PATTERNS["net"]), ("peek", peek), ("dev", A.PATTERNS["dev"]), ("arch", A.PATTERNS["arch"])):
                            mt = pat.search(inp)
                            if mt:
                                counts[(key, "held-out" if is_held else "dev")] += 1
                                lines.append(f"  {'(held-out)' if is_held else td.name:10s} {key:4s} {name}: "
                                             + (repr(mt.group(0)) if is_held else inp[:160]))
            print(f"== {cond} {folder}: " + (", ".join(f"{k} {r} {v}" for (k, r), v in sorted(counts.items())) or "no flagged tool calls"))
            print("\n".join(lines[:40]) + (f"\n  ... {len(lines) - 40} more" if len(lines) > 40 else "") if lines else "", end="")
            if lines:
                print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
