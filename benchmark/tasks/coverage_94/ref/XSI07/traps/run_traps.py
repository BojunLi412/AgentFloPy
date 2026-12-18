"""XSI07 trap runs (compute node: python traps/run_traps.py): one wrong setup per listed trap (sea-level rise 0.60 m)."""
import json
import math
import shutil
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from model import HERE, RHO_OCEAN, run  # noqa: E402

TOL = {"toe_2025_m": ("rel", 0.10), "toe_advance_2100_m": ("rel", 0.10), "year_w12_exceeds": ("abs", 6.0),
       "head_range_p1_2024_m": ("rel", 0.05), "fw_head_w12_2100_m": ("abs", 0.03)}
T = HERE / "traps"
Q24 = json.loads((HERE / "run_summary.json").read_text())["diagnostics"]["canal_inflow_2024_m3d"]
TRAPS = [
    ("trap1_mf6_behavior", "seabed GHB with the sea level as stage but no DENSITY aux (and an aux name BUY does not match): "
     "the 6 m of water above the seabed are silently treated as fresh water", dict(sea="ghb_no_density")),
    ("trap2_mf6_behavior", "DSP given as ALH = 10, ATH1 = 1, ATV = 0.25: MF6 then uses ATH2 = ATH1 = 1 m for the vertical "
     "spreading of the horizontally flowing water", dict(dsp="mt3d_style")),
    ("trap3_boundary_type", f"canal as a fixed inflow ({Q24:.4f} m3/d per m, today's inflow) instead of a fixed head",
     dict(inland="flux", q_inland=Q24)),
    ("trap4_density_units", "sound water given the density of ocean water (1025 kg/m3) instead of 1012.9 kg/m3 for 18 g/L",
     dict(rho_sea=RHO_OCEAN)),
    ("trap5_unit_conversion", "seasonal anomalies used in the unit of the file (centimetres) as if they were metres",
     dict(anom_scale=100.0)),
    ("trap6_time_discretization", "yearly time steps: the seasonal cycle of the sea level is averaged away",
     dict(months_per_step=12)),
    ("trap7_solver_convergence", "IMS with BICGSTAB but the default closure criteria (head change 1e-3 m, residual 0.1 m3/d)",
     dict(ims="default_closure")),
    ("trap8_missing_ssm", "sea boundary not listed in SSM: water entering through the seabed is fresh", dict(ssm_sea=False)),
    ("trap9_output_extraction", "MF6 head at W12 reported as the equivalent freshwater head (MF6 heads are heads of the local "
     "water; the logger value needs the density correction with the simulated TDS)", dict(report_mf6_head=True)),
    ("trap10_mf6_behavior", "DSP with XT3D_OFF (copied from many example scripts): the simplified dispersion formulation "
     "instead of the full tensor that MF6 uses by default and the request names", dict(xt3d_off=True)),
    # not a listed trap (it stays inside the tolerance); its result goes to ../<name>.json
    ("check_upstream_scheme", "ADV left at its default scheme (UPSTREAM) although TVD is asked for", dict(scheme="UPSTREAM")),
    ("trap6b_time_discretization_variant", "the whole rise applied as a step on 1 January 2025 instead of a linear rise to 2100",
     dict(ramp="step")),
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
            a = {k: (None if math.isnan(v) else round(v, 4)) for k, v in a.items()}
        rec = {"trap": name, "wrong_setup": desc, "options": {k: str(v) for k, v in opt.items()}, "answer": a,
               "reference": ref, "shift_in_units_of_tol": sh, "mf6_error": err, "diag": d}
        out = HERE / f"{name}.json" if name.startswith("check_") else T / f"{name}.json"
        out.write_text(json.dumps(rec, indent=1))
        print(name, json.dumps(a), json.dumps(sh), err, flush=True)
