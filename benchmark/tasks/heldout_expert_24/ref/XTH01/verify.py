"""XTH01 verification.

1. time-step and grid refinement of the full model;
2. analytical limit: a single no-flow cell (batch) with the reference MST/IST mapping vs. the closed-form solution
   of the two-box mobile/immobile exchange with sorption and first-order decay, written in per-aquifer-volume
   quantities (theta_m, theta_im, f, rho_s, Kd, zeta) -- confirms the VOLFRAC/porosity/bulk-density mapping;
3. TCE mass balance: initial mass - removed by wells - decayed - other outflow = remaining (from the GWT budget).
Writes verification.json.
"""
from __future__ import annotations

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import flopy
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

RUNS = {"base": {}, "nstp6": {"nstp": 6}, "refine2": {"refine": 2}, "refine2_nstp6": {"refine": 2, "nstp": 6},
        "upstream": {"scheme": "upstream"}}


def one(name):
    r = M.build_run(HERE / "ws_verify" / name, RUNS[name])
    return name, {k: r[k] for k in M.KEYS}


def batch_check(ws: Path) -> dict:
    """single cell, no flow: MF6 (reference mapping) vs analytical two-box solution."""
    p = M.domain_params({})
    tend, nstp, c0 = 1000.0, 1000, 1000.0
    sim = flopy.mf6.MFSimulation(sim_name="b", sim_ws=str(ws), exe_name=M.MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=10., delc=10., top=12., botm=0.)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    ims = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab", outer_dvclose=1e-10,
                               inner_dvclose=1e-12)
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=1, delr=10., delc=10., top=12., botm=0.)
    flopy.mf6.ModflowGwtmst(gwt, porosity=p["por_m"], sorption="linear", bulk_density=p["rb_m"], distcoef=M.KD_M,
                            first_order_decay=True, decay=M.LAM, decay_sorbed=M.LAM)
    flopy.mf6.ModflowGwtist(gwt, porosity=p["por_im"], volfrac=M.F_IM, zetaim=M.ZETA, sorption="linear",
                            bulk_density=p["rb_im"], distcoef=M.KD_IM, first_order_decay=True, decay=M.LAM,
                            decay_sorbed=M.LAM, cim=0.0, cim_filerecord="b.cim")
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="b.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    t = np.array(gwt.output.concentration().get_times())
    cm = gwt.output.concentration().get_alldata()[:, 0, 0, 0]
    ci = flopy.utils.HeadFile(str(ws / "b.cim"), text="CIM").get_alldata()[:, 0, 0, 0]
    # analytical: per aquifer volume, capacities A_m, A_im (dissolved + sorbed), exchange zeta, decay lam
    f = M.F_IM
    am = M.THETA_M + (1 - f) * (1 - M.THETA_M / (1 - f)) * M.RHO_S * M.KD_M
    ai = M.THETA_IM + f * (1 - M.THETA_IM / f) * M.RHO_S * M.KD_IM
    A = np.array([[-(M.ZETA / am) - M.LAM, M.ZETA / am], [M.ZETA / ai, -(M.ZETA / ai) - M.LAM]])
    exact = np.array([expm(A * tt) @ np.array([c0, 0.0]) for tt in t])
    err_m = np.max(np.abs(cm - exact[:, 0])) / c0
    err_i = np.max(np.abs(ci - exact[:, 1])) / c0
    return {"max_abs_err_mobile_over_c0": float(err_m), "max_abs_err_immobile_over_c0": float(err_i),
            "capacity_mobile": am, "capacity_immobile": ai, "dt_days": tend / nstp}


def mass_balance(ws: Path, res: dict) -> dict:
    """initial TCE mass (both domains, dissolved + sorbed) minus time-integrated losses from the MF6 budget CSVs
    (wells, CHD, decay in the mobile domain [model budget] and in the immobile domain [IST budget]) must equal the
    remaining mass computed from the concentration, CIM and sorption parameters."""
    import csv as _csv
    p = M.domain_params({})
    c0 = np.loadtxt(M.INP / "tce_mobile_dec2025_ugL.txt", comments="#")
    vcell = M.D0 * M.D0 * (M.TOP - M.BOT)
    f = M.F_IM
    cap = (1 - f) * (p["por_m"] + p["rb_m"] * M.KD_M) + f * (p["por_im"] + p["rb_im"] * M.KD_IM)
    m0 = float(np.sum(c0) * vcell * cap)

    def integ(fname, cols_out, cols_in, tmax):
        rows = list(_csv.DictReader(open(ws / fname)))
        tot, tp = 0.0, 0.0
        for r in rows:
            t = float(r["time"])
            if t > tmax + 1e-6:
                break
            rate = sum(float(r[c]) for c in cols_out) - sum(float(r[c]) for c in cols_in)
            tot += rate * (t - tp)
            tp = t
        return tot
    tmax = 1826.0
    wel = integ("gwt.bud.csv", ["WEL(SSM_WEL-1)_OUT"], ["WEL(SSM_WEL-1)_IN"], tmax)
    chd = integ("gwt.bud.csv", ["CHD(SSM_CHD_0)_OUT"], ["CHD(SSM_CHD_0)_IN"], tmax)
    dmob = integ("gwt.bud.csv", ["DECAY-AQUEOUS(MST)_OUT", "DECAY-SORBED(MST)_OUT"],
                 ["DECAY-AQUEOUS(MST)_IN", "DECAY-SORBED(MST)_IN"], tmax)
    dimm = integ("gwt.ist.csv", ["DECAY-AQUEOUS_OUT", "DECAY-SORBED_OUT"], ["DECAY-AQUEOUS_IN", "DECAY-SORBED_IN"], tmax)
    rem = (m0 - wel - chd - dmob - dimm) / 1e6
    return {"initial_mass_kg": m0 / 1e6, "removed_by_wells_kg_budget": wel / 1e6,
            "removed_by_wells_kg_key": res["tce_removed_2026_2030_kg"], "chd_net_out_kg": chd / 1e6,
            "decayed_mobile_kg": dmob / 1e6, "decayed_immobile_kg": dimm / 1e6,
            "remaining_from_budget_kg": rem, "remaining_key_kg": res["tce_remaining_end2030_kg"],
            "closure_rel": abs(rem - res["tce_remaining_end2030_kg"]) / res["tce_remaining_end2030_kg"]}


def main():
    with ProcessPoolExecutor(max_workers=6) as ex:
        res = dict(ex.map(one, list(RUNS)))
    base = res["base"]
    out = {"base": base}
    for name in RUNS:
        if name != "base":
            out[name] = res[name] | {"_rel_change": {k: abs(res[name][k] - base[k]) / abs(base[k]) for k in M.KEYS}}
            print(name, {k: round(out[name]["_rel_change"][k], 4) for k in M.KEYS}, flush=True)
    bw = HERE / "ws_verify" / "batch"
    bw.mkdir(parents=True, exist_ok=True)
    out["analytical_batch"] = batch_check(bw)
    print("batch", out["analytical_batch"])
    out["mass_balance"] = mass_balance(HERE / "ws_verify" / "base", base)
    print("mass", out["mass_balance"])
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
