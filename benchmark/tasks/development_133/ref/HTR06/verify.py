"""HTR06 verification: time-step refinement (0.5 d, 2 d) and horizontal grid refinement (2.5 m)."""
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import model as m

HERE = Path(__file__).resolve().parent
RUNS = {"dt0.5": dict(dt=0.5), "dt2": dict(dt=2.0), "d2.5": dict(d=2.5)}


def one(item):
    name, kw = item
    return name, m.run(HERE / f"verify_{name}", **kw)


if __name__ == "__main__":
    ref = json.loads((HERE / "answer.json").read_text())
    out = {"reference": ref}
    with ProcessPoolExecutor(max_workers=3) as ex:
        for name, a in ex.map(one, RUNS.items()):
            out[name] = {k: {"value": a[k], "rel_change": (a[k] - ref[k]) / ref[k]} for k in ref}
    (HERE / "verification.json").write_text(json.dumps(out, indent=2))
    print(json.dumps(out, indent=2))
