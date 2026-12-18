"""XTH03 verification.

1. time-step refinement (2 steps per quarter) and grid refinement (5 m cells) of the API-coupled reference;
2. alternative formulation: offline sequential coupling (offline_chain.py: each daughter run separately with an SRC
   package whose per-period loading is computed from the saved parent concentrations);
3. analytical limit: a single no-flow cell with the 4-species chain, MF6 + API coupling vs. the closed-form
   (matrix-exponential) Bateman solution with retardation and decay of dissolved + sorbed mass;
4. sensitivity to the ATV value (vertical flow only) to show it does not matter.
Writes verification.json.
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import flopy
from modflowapi import ModflowApi
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

RUNS = {"base": {}, "nsub2": {"nsub": 2}, "refine2": {"refine": 2}, "atv_0.8": {"atv_value": 0.8}}


def one(name):
    if name == "offline":
        import offline_chain as O
        r = O.build_run(HERE / "ws_verify" / "offline")
        vc = np.array(r["_pw4"]["VC"])
        yr = O.T0 + np.arange(1, len(vc) + 1) * (O.YEAR / 4.0) / O.YEAR
        out = {"vc_pw4_2030_ug_per_L": float(vc[-1]), "cdce_pw4_2030_ug_per_L": float(r["_pw4"]["DCE"][-1]),
               "vc_pw4_peak_ug_per_L": float(vc.max())}
        i = int(np.where(vc > M.VC_LEVEL)[0][0])
        out["year_vc_pw4_first_exceeds_10_ug_per_L"] = float(yr[i - 1] + (M.VC_LEVEL - vc[i - 1]) / (vc[i] - vc[i - 1]) * (yr[i] - yr[i - 1]))
        shutil.rmtree(HERE / "ws_verify" / "offline", ignore_errors=True)
        return name, out
    out = HERE / "ws_verify" / f"{name}.result.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([sys.executable, str(HERE / "run_one.py"), str(HERE / "ws_verify" / name), json.dumps(RUNS[name]),
                    str(out)], check=False)
    r = json.loads(out.read_text())
    return name, {k: r[k] for k in M.KEYS}


def batch_check(ws: Path) -> dict:
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    nper, dt = 80, 30.0
    sim = flopy.mf6.MFSimulation(sim_name="b", sim_ws=str(ws), exe_name=M.MF6)
    flopy.mf6.ModflowTdis(sim, nper=nper, perioddata=[(dt, 1, 1.0)] * nper)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    dis = dict(nlay=1, nrow=1, ncol=1, delr=10., delc=10., top=3., botm=0.)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf)
    flopy.mf6.ModflowGwfic(gwf, strt=2.0)
    for i, sp in enumerate(M.SPECIES):
        nm = sp.lower()
        g = flopy.mf6.ModflowGwt(sim, modelname=nm)
        ims = flopy.mf6.ModflowIms(sim, filename=f"{nm}.ims", linear_acceleration="bicgstab", outer_dvclose=1e-10,
                                   inner_dvclose=1e-12)
        sim.register_ims_package(ims, [nm])
        flopy.mf6.ModflowGwtdis(g, **dis)
        flopy.mf6.ModflowGwtmst(g, porosity=M.POR, sorption="linear", bulk_density=M.RHOB, distcoef=M.kd(sp),
                                first_order_decay=True, decay=M.lam(sp), decay_sorbed=M.lam(sp))
        flopy.mf6.ModflowGwtadv(g)
        flopy.mf6.ModflowGwtic(g, strt=1000.0 if i == 0 else 0.0)
        if i > 0:
            flopy.mf6.ModflowGwtsrc(g, pname="SRC-1", maxbound=1, stress_period_data={0: [((0, 0, 0), 0.0)]})
        flopy.mf6.ModflowGwtoc(g, concentration_filerecord=f"{nm}.ucn", saverecord=[("CONCENTRATION", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb=nm, filename=f"gwf_{nm}.gwfgwt")
    sim.write_simulation(silent=True)
    g = {"d": 10.0, "nrow": 1, "ncol": 1}
    mf6 = ModflowApi(M.LIBMF6, working_directory=str(ws))
    mf6.initialize()
    vcell = 10.0 * 10.0 * 3.0
    x = {sp: mf6.get_value_ptr(mf6.get_var_address("X", sp.upper())) for sp in M.SPECIES}
    rate = {sp: mf6.get_value_ptr(f"__INPUT__/{sp.upper()}/SRC-1/SMASSRATE") for sp in M.SPECIES[1:]}
    fac = {M.SPECIES[i + 1]: M.production_factor(M.SPECIES[i], M.SPECIES[i + 1], {}) * vcell for i in range(3)}
    hist = []
    while mf6.get_current_time() < mf6.get_end_time() - 1e-6:
        mf6.prepare_time_step(mf6.get_time_step())
        for isol in range(1, 6):
            if isol >= 3:
                dn, pa = M.SPECIES[isol - 2], M.SPECIES[isol - 3]
                rate[dn][:] = fac[dn] * np.maximum(x[pa][:1], 0.0)
            mf6.prepare_solve(isol)
            for _ in range(100):
                if mf6.solve(isol):
                    break
            mf6.finalize_solve(isol)
        mf6.finalize_time_step()
        hist.append([mf6.get_current_time()] + [float(x[sp][0]) for sp in M.SPECIES])
    mf6.finalize()
    hist = np.array(hist)
    # analytical Bateman chain with retardation: dC_i/dt = -k_i C_i + y_i k_{i-1} R_{i-1}/R_i C_{i-1}
    R = [1 + M.RHOB * M.kd(sp) / M.POR for sp in M.SPECIES]
    k = [M.lam(sp) for sp in M.SPECIES]
    A = np.zeros((4, 4))
    for i in range(4):
        A[i, i] = -k[i]
        if i > 0:
            A[i, i - 1] = (M.MW[M.SPECIES[i]] / M.MW[M.SPECIES[i - 1]]) * k[i - 1] * R[i - 1] / R[i]
    ex = np.array([expm(A * t) @ np.array([1000.0, 0, 0, 0]) for t in hist[:, 0]])
    # implicit Euler with dt=30 d is first order: compare with the analytical solution and with dt-halving trend
    err = np.max(np.abs(hist[:, 1:] - ex), axis=0) / np.max(ex, axis=0)
    return {"max_rel_err_vs_analytical_by_species": dict(zip(M.SPECIES, err.tolist())),
            "note": "single cell, implicit Euler, dt = 30 d; errors are the first-order time-stepping error",
            "vc_peak_mf6": float(hist[:, 4].max()), "vc_peak_exact": float(ex[:, 3].max())}


def main():
    names = list(RUNS) + ["offline"]
    with ThreadPoolExecutor(max_workers=5) as ex:
        res = dict(ex.map(one, names))
    base = res["base"]
    out = {"base": base}
    for nm in names:
        if nm == "base":
            continue
        out[nm] = res[nm] | {"_change": {k: (res[nm][k] - base[k]) for k in M.KEYS},
                             "_rel_change": {k: abs(res[nm][k] - base[k]) / abs(base[k]) for k in M.KEYS}}
        print(nm, {k: round(out[nm]["_rel_change"][k], 4) for k in M.KEYS},
              {k: round(out[nm]["_change"][k], 3) for k in M.KEYS}, flush=True)
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))
    out["batch_bateman"] = batch_check(HERE / "ws_verify" / "batch")
    print(out["batch_bateman"])
    (HERE / "verification.json").write_text(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
