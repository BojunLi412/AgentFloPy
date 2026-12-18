"""HSW02 verification: (1) forward run at the fitted K reproduces V_obs and closes the volume balance
(rain = outflow + infiltration + surface storage left); (2) re-calibration with 5-s time steps;
(3) re-calibration on a 10-m grid (grid is specified in the task)."""
import json, re, sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import model as m
here = Path(__file__).parent


def cal(kw):
    tag = "_".join(f"{a}{b}" for a, b in kw.items())
    k, hist = m.calibrate(here / f"verify_{tag}", **kw)
    return tag, k


if __name__ == "__main__":
    k = json.loads((here / "answer.json").read_text())["soil_vertical_K_m_per_d"]
    res = {"ref_K": k}
    v = m.build(here / "verify_fwd", k)
    res["forward_outflow_volume_m3"] = v
    res["V_obs_m3"] = m.V_OBS
    blk = (here / "verify_fwd" / "olf.lst").read_text()
    blk = blk[blk.rfind("VOLUME BUDGET FOR ENTIRE MODEL"):]
    for nm in ("PCP", "ZDG", "STO"):
        res[f"cum_{nm}_in,out_m3"] = [float(x) for x in re.findall(rf"\b{nm}\s*=\s*([-\d.E+]+)\s+{nm}\s*=", blk)]
    f = re.findall(r"FLOW-JA-FACE\s*=\s*([-\d.E+]+)\s+FLOW-JA-FACE\s*=\s*([-\d.E+]+)\s+OLF-GWF", blk)
    res["cum_infiltration_m3"] = float(f[1][0]) - float(f[0][0])
    res["rain_volume_m3"] = m.RAIN * m.T_RAIN * m.NCOL * m.NROW * m.DX ** 2
    with ProcessPoolExecutor(2) as ex:
        for tag, kk in ex.map(cal, [{"dt": 5.0}, {"dx": 10.0}]):
            res[f"recalibrated_{tag}"] = kk
            res[f"recalibrated_{tag}_rel_diff"] = (kk - k) / k
    (here / "verify.json").write_text(json.dumps(res, indent=2))
    print(json.dumps(res, indent=2))
