"""HTR07 verification: time-step and grid refinement; nominal (unlimited) zero-order removal bound."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
RUNS = {"dt5": dict(dt=5.0), "dt20": dict(dt=20.0), "d10m": dict(d=10.0)}


def one(item):
    name, kw = item
    return name, m.run(HERE / f"verify_{name}", **kw)


if __name__ == "__main__":
    ref = json.loads((HERE / "answer.json").read_text())
    x0, x1, y0, y1 = m.ZONE
    out = {"reference": ref,
           "nominal_unlimited_removal_kgN_per_yr": m.DENIT_G_M3AQ_YR * (x1 - x0) * (y1 - y0) * m.B / 1000.0}
    with ProcessPoolExecutor(max_workers=3) as ex:
        for name, a in ex.map(one, RUNS.items()):
            out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
    (HERE / "verification.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
