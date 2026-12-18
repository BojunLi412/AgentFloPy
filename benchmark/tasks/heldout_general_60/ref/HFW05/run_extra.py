"""Robustness fits for HFW05 (verification): uniform-flux WEL instead of MAW, and 120 time steps x1.06."""
import json
from multiprocessing import Pool
from pathlib import Path
import model

HERE = Path(__file__).resolve().parent


def job(args):
    name, variant, kw = args
    return name, model.fit(variant, **kw)


if __name__ == "__main__":
    jobs = [("wel_uniform_flux", "wel_uniform", {}), ("maw_120_steps", "reference", {"nstp": 120, "tsm": 1.06})]
    with Pool(2) as p:
        res = dict(p.map(job, jobs))
    (HERE / "fits_robustness.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
