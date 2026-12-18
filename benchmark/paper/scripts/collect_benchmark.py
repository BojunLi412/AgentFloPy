"""Composition of the 328-task benchmark: aggregate counts only (no task ids, texts or keys are written).

    python paper/scripts/collect_benchmark.py   ->  paper/data/benchmark_composition.json
"""
import collections
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PARTS = ["Held-out: expert", "Held-out: general", "Held-out: coverage", "Development", "Published models"]
MODELS = ["GWF", "GWT", "GWE", "PRT", "CHF", "OLF"]


def part_of(d, rec):
    if d == "heldout_expert_24":
        return PARTS[0]
    if d == "heldout_general_60":
        return PARTS[1]
    if d == "coverage_94":
        return PARTS[3] if rec.get("split") == "dev" else PARTS[2]
    if d == "development_133":
        return PARTS[3]
    if d == "published_models":
        return PARTS[4]
    return None


def norm_pkg(p):
    p = str(p).upper().strip()
    p = re.sub(r"^(GWF|GWT|GWE|PRT|CHF|OLF)6?[-: ]+", "", p)
    p = re.split(r"[ :(/,]", p)[0].rstrip("6")
    return p


CLASSES = ["Groundwater flow", "Wells, streams, lakes, unsaturated zone", "Land subsidence", "Solute transport",
           "Particle tracking", "Density-dependent flow", "Heat transport", "Surface-water flow"]


def klass(rec):
    """Groundwater problem class from the task's model types and packages (same rule as collect_capability.py,
    with the multi-aquifer-well tasks counted with the other advanced stress packages)."""
    ms = {str(m).upper().rstrip("6") for m in (rec.get("models") or [])}
    pk = {norm_pkg(p) for p in (rec.get("packages") or [])}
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
    if pk & {"SFR", "LAK", "UZF", "MVR", "MAW"}:
        return "Wells, streams, lakes, unsaturated zone"
    return "Groundwater flow"


out = {"class_part": collections.defaultdict(collections.Counter), "part_tier": collections.defaultdict(collections.Counter), "model_type": collections.Counter(),
       "packages": collections.Counter(), "exchanges": collections.Counter(), "trap_types": collections.Counter(),
       "n_keys": collections.Counter(), "n": 0, "tasks_with_traps": 0, "traps_total": 0}
for d in ("heldout_expert_24", "heldout_general_60", "coverage_94", "development_133", "published_models"):
    for line in (ROOT / "tasks" / d / "tasks.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        r = json.loads(line)
        part = part_of(d, r)
        out["n"] += 1
        out["part_tier"][part][r["tier"]] += 1
        out["class_part"][klass(r)]["Held-out" if part.startswith("Held-out") else part] += 1
        ms = {str(m).upper().rstrip("6") for m in (r.get("models") or [])}
        pk = set()
        for p in r.get("packages") or []:
            q = norm_pkg(p)
            raw = str(p).upper()
            if re.fullmatch(r"(GWF|GWT|GWE|PRT|CHF|OLF)6?-?(GWF|GWT|GWE|PRT|CHF|OLF)6?", raw.replace(" ", "")):
                out["exchanges"][re.sub("6", "", raw.replace(" ", "").replace("-", "")).replace("GWF", "GWF-", 1).rstrip("-")] += 1
                continue
            if q in MODELS:
                ms.add(q)
                continue
            if q and q != "API":
                pk.add(q)
        for m in ms & set(MODELS):
            out["model_type"][m] += 1
        for q in pk:
            out["packages"][q] += 1
        tt = r.get("trap_types") or []
        out["traps_total"] += len(tt)
        out["tasks_with_traps"] += bool(tt)
        for t in set(tt):
            out["trap_types"][t] += 1
        out["n_keys"][len(r.get("keys") or [])] += 1
res = {"n": out["n"], "parts": PARTS, "classes": CLASSES, "class_part": {c: dict(out["class_part"][c]) for c in CLASSES}, "part_tier": {p: dict(out["part_tier"][p]) for p in PARTS},
       "model_type": dict(out["model_type"]), "packages": dict(out["packages"].most_common()),
       "exchanges": dict(out["exchanges"]), "trap_types": dict(out["trap_types"].most_common()),
       "tasks_with_traps": out["tasks_with_traps"], "traps_total": out["traps_total"],
       "n_keys": dict(sorted(out["n_keys"].items()))}
(ROOT / "paper" / "data" / "benchmark_composition.json").write_text(json.dumps(res, indent=1))
print({k: v for k, v in res.items() if k != "packages"})
print(len(res["packages"]), list(res["packages"].items()))
