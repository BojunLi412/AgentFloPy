"""Which known trap did each wrong run fall into? (development tasks only; no model calls)

    python harness/failure_census.py [--conds opus_v25_nh,opus_bare_nh,...] [--list]

Every development task of benchmark 3 lists its silent traps, and its reference folder holds the wrong answer each
trap produces (ref/<id>/traps/*.json). A wrong run whose answer equals a trap's answer (every key within 2 %) fell
into that trap. The census counts, per condition, the wrong runs by the type of trap they match, and those that
match no listed trap ("other"). It shows what the agent's checks still let through, and so which new check would
pay most.
"""
import argparse
import collections
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import grade as G  # noqa: E402
import paths as P  # noqa: E402

S, R = P.set_dir("bench3"), P.runs_dir("bench3")


def num(v):
    return isinstance(v, (int, float)) and not isinstance(v, bool)


def trap_answers(tid: str, keys: list) -> dict:
    """{trap name: {key: value}} from whatever json files the builder left in ref/<id>/traps/."""
    out = {}

    def walk(name, node):
        if not isinstance(node, dict):
            return
        ans = node.get("answer") if isinstance(node.get("answer"), dict) else node
        got = {}
        for k in keys:
            v = ans.get(k)
            if isinstance(v, dict):
                v = v.get("value", v.get("answer"))
            if num(v) or v is None and k in ans:
                got[k] = v
        if got and name:
            out.setdefault(name, {}).update(got)
            return
        for k, v in node.items():
            walk(f"{name}/{k}" if name else str(k), v)
    d = S / "ref" / tid / "traps"
    for f in sorted(d.glob("*.json")) if d.is_dir() else []:
        try:
            walk("" if f.stem in ("summary", "results", "trap_results") else f.stem, json.loads(f.read_text()))
        except (json.JSONDecodeError, UnicodeDecodeError):
            pass
    return out


def same(a, b, rel=0.02):
    if a is None or b is None or (num(b) and isinstance(b, float) and math.isnan(b)):
        return a is None and (b is None or (isinstance(b, float) and math.isnan(b)))
    if not num(a) or not num(b):
        return False
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-30)


def trap_type(rec: dict, name: str) -> str:
    """Type of the listed trap whose text shares most words with the trap's file name (builders name them freely)."""
    words = {w for w in name.lower().replace("/", "_").replace("-", "_").split("_") if len(w) > 2}
    best, score = "unlabelled", 0
    for typ, text in zip(rec.get("trap_types", []), rec.get("traps", [])):
        t = text.lower()
        s = sum(w in t for w in words)
        if s > score:
            best, score = typ, s
    return best


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--conds", default="opus_v25_nh,opus_bare_nh,sonnet55_v25_nh,sonnet55_bare_nh,haiku55_v25_nh,haiku55_bare_nh")
    ap.add_argument("--list", action="store_true", help="also list every wrong run with the trap it matches")
    a = ap.parse_args()
    recs = [json.loads(x) for x in (S / "tasks.jsonl").read_text().splitlines() if x.strip()]
    key = json.loads((S / "key" / "answers.json").read_text())
    traps = {r["id"]: trap_answers(r["id"], r["keys"]) for r in recs}
    print(f"{sum(bool(v) for v in traps.values())} of {len(recs)} development tasks have recorded trap answers "
          f"({sum(len(v) for v in traps.values())} trap runs)\n")
    total = collections.Counter()
    for c in a.conds.split(","):
        wrong, by, rows = 0, collections.Counter(), []
        for r in recs:
            meta = R / "_meta" / c / r["id"]
            if not (meta / "result.json").exists():
                continue
            g = G.grade_task(r, key[r["id"]], R / c / r["id"], meta)
            if g["status"] == "CORRECT":
                continue
            wrong += 1
            got = {k: v.get("got") for k, v in (g.get("keys") or {}).items()}
            if g["status"] in ("MISSING", "NO_MF6", "NO_OUTPUT_READ") or not got:
                kind, name = ("no answer" if g["status"] == "MISSING" else "right numbers, failed a file check"), ""
            else:
                hit = [n for n, ans in traps[r["id"]].items() if ans and all(same(got.get(k), v) for k, v in ans.items())]
                name = hit[0] if hit else ""
                kind = trap_type(r, name) if hit else "other (no listed trap matches)"
            by[kind] += 1
            total[kind] += 1
            rows.append(f"      {r['id']} {kind}" + (f" [{name}]" if name else ""))
        print(f"{c}: {wrong} wrong runs -> " + ", ".join(f"{k} {v}" for k, v in by.most_common()))
        if a.list:
            print("\n".join(rows))
    print("\nall conditions together: " + ", ".join(f"{k} {v}" for k, v in total.most_common()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
