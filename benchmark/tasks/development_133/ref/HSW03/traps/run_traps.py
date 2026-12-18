"""HSW03 trap runs: each trap made wrong in turn; shifts compared to the task tolerances."""
import json
import sys
from pathlib import Path

here = Path(__file__).parent
sys.path.insert(0, str(here.parent))
import model as m  # noqa: E402

TOL = {"max_depth_at_inlet_m": ("rel", 0.03), "duration_depth_above_5cm_min": ("abs", 0.5)}
TRAPS = {
    "T1_hyetograph_ts_linear": dict(hyeto="ts_linear"),
    "T2_rain_not_stopped": dict(hyeto="no_stop"),
    "T3_zdg_inlet": dict(outlet="ZDG"),
    "T4_one_step_per_period": dict(one_step=True),
}
ref = json.loads((here.parent / "answer.json").read_text())
summary = {}
for name, kw in TRAPS.items():
    try:
        a = m.answer_from(m.build(here / name, **kw))
    except Exception as e:
        print(name, 'FAILED', str(e)[-300:]); continue
    out = {}
    for k, (kind, tol) in TOL.items():
        d = a[k] - ref[k]
        sh = d / ref[k] if kind == "rel" else d
        out[k] = {"trap": a[k], "ref": ref[k], "shift": sh, "shift_over_tol": abs(sh) / tol}
    (here / f"{name}.json").write_text(json.dumps(out, indent=2))
    summary[name] = {k: round(v["shift_over_tol"], 2) for k, v in out.items()}
(here / "summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
