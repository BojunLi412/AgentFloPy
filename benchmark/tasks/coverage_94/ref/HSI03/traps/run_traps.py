"""HSI03 trap runs (compute node: python traps/run_traps.py): the whole workflow with one wrong setup per trap."""
import json
import math
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from model import C_SEA, HERE, RECH, SG_SEA, workflow  # noqa: E402

TOL = {"toe_stage1_m": ("rel", 0.07), "q_max_m3d_per_km": ("abs", 15.0), "toe_at_q_max_m": ("rel", 0.06),
       "tds_at_150_gL": ("rel", 0.25)}
T = HERE / "traps"
TRAPS = [
    ("trap1_solver_convergence", "IMS with BICGSTAB and enough iterations but the default closure criteria (head change "
     "1e-3 m, residual 0.1 m3/d): normal termination with a flow-budget error of several per cent (with every IMS "
     "setting at its default the run stops with a convergence failure, so that case is not silent)",
     dict(ims="default_closure")),
    ("trap1b_solver_convergence_variant", "IMS complexity COMPLEX (head closure 0.1 m)", dict(ims="COMPLEX")),
    ("trap2_mf6_behavior", "DSP given as ALH = 10, ATH1 = 1, ATV = 0.25 (MT3D/SEAWAT habit): MF6 then uses ATH2 = ATH1 = 1 m "
     "for the vertical spreading of the horizontally flowing water", dict(ath2="mt3d_style")),
    ("trap3_boundary_type", "seabed cells as constant head 0 m (CHD) instead of a head-dependent boundary through the silt "
     "with sea-water density", dict(sea="chd")),
    ("trap3b_boundary_type_variant", "seabed cells as constant head 0 m and constant concentration 35 g/L", dict(sea="chd_cnc")),
    ("trap4_missing_ssm", "sea boundary not listed in SSM: water entering through the seabed is fresh", dict(ssm_sea=False)),
    ("trap5_density_units", "specific gravities used as densities (slope 0.025/35 per g/L) with DENSEREF left at 1000",
     dict(drhodc=(SG_SEA - 1.0) / C_SEA)),
    ("trap6_unit_conversion", "recharge 182.5 mm/yr divided by 1000 only (0.1825 m/d instead of 5.0e-4 m/d)", dict(rech=0.1825)),
    ("trap7_mf6_behavior", "DSP with XT3D_OFF (copied from many example scripts): the simplified dispersion formulation "
     "instead of the full tensor that MF6 uses by default and the request names", dict(xt3d_off=True)),
]


def job(t):
    name, desc, opt = t
    try:
        ans, log = workflow(T / ("tmp_" + name), **opt)
        err = None
    except AssertionError as ex:
        ans, log, err = None, [], str(ex)
    shutil.rmtree(T / ("tmp_" + name), ignore_errors=True)
    return name, ans, log, err


if __name__ == "__main__":
    ref = json.loads((HERE / "answer.json").read_text())
    only = sys.argv[1:]
    todo = [t for t in TRAPS if not only or t[0] in only]
    with Pool(min(8, len(todo))) as p:
        res = p.map(job, todo, chunksize=1)
    TRAPS[:] = todo
    for (name, desc, opt), (_, ans, log, err) in zip(todo, res):
        sh = {}
        if ans is not None:
            for k in TOL:
                v = ans[k]
                if v is None or math.isnan(v) or math.isinf(v):
                    sh[k] = "undefined (no limit / no wedge)"
                else:
                    sh[k] = round((v - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 2)
            ans = {k: (None if (math.isnan(v) or math.isinf(v)) else round(v, 3)) for k, v in ans.items()}
        rec = {"trap": name, "wrong_setup": desc, "options": {k: str(v) for k, v in opt.items()}, "answer": ans,
               "reference": ref, "shift_in_units_of_tol": sh, "mf6_error": err,
               "max_flow_pct_discrepancy": max([r["flow_max_pct_discrepancy"] for r in log], default=None)}
        (T / f"{name}.json").write_text(json.dumps(rec, indent=1))
        print(name, json.dumps(ans), json.dumps(sh), err, flush=True)
