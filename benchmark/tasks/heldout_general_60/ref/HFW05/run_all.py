"""Run the HFW05 reference fit and the trap fits in parallel (compute node)."""
import json
import sys
from multiprocessing import Pool
from pathlib import Path
import model

HERE = Path(__file__).resolve().parent
VARIANTS = ["reference", "maw_single_connection", "k33_default", "report_Ss_as_S", "coarse_steps"]


def job(v):
    try:
        return v, model.fit(v)
    except Exception as e:  # noqa
        return v, {"error": repr(e)}


if __name__ == "__main__":
    model.observations()
    with Pool(len(VARIANTS)) as p:
        res = dict(p.map(job, VARIANTS))
    (HERE / "fits.json").write_text(json.dumps(res, indent=1))
    r = res["reference"]
    (HERE / "answer.json").write_text(json.dumps(
        {"transmissivity_m2_per_d": r["transmissivity_m2_per_d"], "storativity": r["storativity"]}, indent=1))
    print(json.dumps(res, indent=1))
