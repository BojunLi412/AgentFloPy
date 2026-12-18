"""MSW02 trap runs: each trap made wrong in turn; shifts compared to the task tolerances."""
import json
import sys
from pathlib import Path

here = Path(__file__).parent
sys.path.insert(0, str(here.parent))
import model as m  # noqa: E402

TOL = {"peak_outflow_L_per_s": ("rel", 0.03), "infiltration_volume_0_3h_m3": ("rel", 0.03)}
TRAPS = {
    "T1_no_olf_sto": dict(olf_sto=False),
    "T2_rain_not_stopped": dict(rain_stop=False),
    "T3_gwf_confined_storage": dict(gwf_iconvert=0),
}
ref = json.loads((here.parent / "answer.json").read_text())
summary = {}
for name, kw in TRAPS.items():
    a = m.answer_from(m.build(here / name, **kw))
    out = {}
    for k, (kind, tol) in TOL.items():
        d = a[k] - ref[k]
        sh = d / ref[k] if kind == "rel" else d
        out[k] = {"trap": a[k], "ref": ref[k], "shift": sh, "shift_over_tol": abs(sh) / tol}
    (here / f"{name}.json").write_text(json.dumps(out, indent=2))
    summary[name] = {k: round(v["shift_over_tol"], 2) for k, v in out.items()}
(here / "summary.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))
