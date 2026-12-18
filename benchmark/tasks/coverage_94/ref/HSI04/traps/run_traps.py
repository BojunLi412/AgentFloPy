"""HSI04 trap runs (python traps/run_traps.py): one wrong setup per listed trap."""
import json
import math
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from model import C_BR, HERE, RHO_BR_GCM3, K_MS, run  # noqa: E402

TOL = {"toe_1996_m": ("rel", 0.05), "toe_2020_m": ("rel", 0.08), "years_to_half_brine_mw": ("abs", 1.0)}
T = HERE / "traps"
Q96 = json.loads((HERE / "run_summary.json").read_text())["diagnostics"]["inland_inflow_1996_m3d"]
TRAPS = [
    ("trap1_mf6_behavior", "VSC with the viscosities in Pa s but VISCREF not set: MF6 uses 1.0, so mu/mu_ref stays 1.000 "
     "to 1.001 and the brine is as mobile as fresh water (same result as leaving VSC out)", dict(vsc="viscref_default")),
    ("trap2_data_issue", "lake_stage.csv used as labelled: values converted from feet to metres (-126.2 ... -128.0 m)",
     dict(stage_correct=False)),
    ("trap3_inlet_type", "lake-face cells without the fixed TDS: only the inflowing water is given 300 g/L (SSM), so "
     "the cells freshen where water leaves and the constant head no longer means brine pressure", dict(lake="chd_ssm")),
    ("trap4_boundary_type", f"inland end as a fixed inflow ({Q96:.4f} m3/d per m, the 1996 inflow) instead of a fixed head",
     dict(inland="flux", q_inland=Q96)),
    ("trap5_mf6_behavior", "lake-face heads entered as SEAWAT-style equivalent freshwater heads", dict(lake="chd_efh")),
    ("trap6_density_units", "densities in g/cm3 (slope 0.21/300 per g/L) with DENSEREF left at 1000",
     dict(drhodc=(RHO_BR_GCM3 - 1.0) / C_BR)),
    # not listed traps (inside the tolerance); results go to ../<name>.json
    ("check_upstream_scheme", "ADV left at its default scheme (UPSTREAM) although TVD is asked for", dict(scheme="UPSTREAM")),
    ("check_xt3d_off", "DSP with XT3D_OFF although the full dispersion tensor (MF6 default) is asked for", dict(xt3d_off=True)),
]


def job(t):
    name, desc, opt = t
    try:
        a, d = run(T / ("tmp_" + name), **opt)
        err = None
    except AssertionError as ex:
        a, d, err = None, None, str(ex)
    shutil.rmtree(T / ("tmp_" + name), ignore_errors=True)
    return name, a, d, err


if __name__ == "__main__":
    ref = json.loads((HERE / "answer.json").read_text())
    only = sys.argv[1:]
    todo = [t for t in TRAPS if not only or t[0] in only]
    with Pool(min(8, len(todo))) as p:
        res = p.map(job, todo, chunksize=1)
    for (name, desc, opt), (_, a, d, err) in zip(todo, res):
        sh = {}
        if a is not None:
            for k in TOL:
                v = a[k]
                sh[k] = "undefined (no crossing)" if math.isnan(v) else round((v - ref[k]) / (TOL[k][1] * (ref[k] if TOL[k][0] == "rel" else 1.0)), 2)
            a = {k: (None if math.isnan(v) else round(v, 3)) for k, v in a.items()}
        rec = {"trap": name, "wrong_setup": desc, "options": {k: str(v) for k, v in opt.items()}, "answer": a,
               "reference": ref, "shift_in_units_of_tol": sh, "mf6_error": err, "diag": d}
        out = HERE / f"{name}.json" if name.startswith("check_") else T / f"{name}.json"
        out.write_text(json.dumps(rec, indent=1))
        print(name, json.dumps(a), json.dumps(sh), err, flush=True)
