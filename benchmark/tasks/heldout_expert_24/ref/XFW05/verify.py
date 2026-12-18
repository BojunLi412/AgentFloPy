"""Independent verification of XFW05 (writes verification.json).
- time refinement: 30/30 -> 90/90 steps
- grid refinement: the same nested design refined 3x (166.7-ft base cells, 41.7-ft wellfield cells; wells, PZ-1
  and DW-7 stay at cell centres)
- alternative discretisation: uniform 125-ft DIS grid with the same formulation (independent model code path)
- hand check of the VARIABLECV formulation at PZ-1 (steady state): vertical flow
  q = A (h1 - h2) / ((h1 - 940)/2/Kv1 + 40/Kv2) compared with the MF6 FLOW-JA-FACE value
"""
import os, sys, json, shutil, warnings
import numpy as np
from concurrent.futures import ProcessPoolExecutor
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import model  # noqa: E402
import make_inputs as mk  # noqa: E402
import flopy  # noqa: E402

TOL = {"pz1_dh_ss_ft": ("abs", 0.1), "pz1_dd_90d_ft": ("rel", 0.05), "pz1_dd_2yr_ft": ("rel", 0.03)}


def fine_grid():
    g = mk.build_disu(mk.nested_cells(base=500.0 / 3.0, refine=4))
    g = {k: v for k, v in g.items() if k != "cells"}
    g["ja"] = [m + 1 for m in g["ja"]]
    return g


def dis_model(ws, nstp=(30, 30), tsmult=(1.1, 1.05)):
    """Uniform 125-ft DIS version of the same model."""
    if os.path.isdir(ws):
        shutil.rmtree(ws)
    n, d = 100, 125.0
    sim = flopy.mf6.MFSimulation(sim_name="dis", sim_ws=ws, exe_name=model.MF6)
    flopy.mf6.ModflowTdis(sim, nper=3, time_units="days",
                          perioddata=[(1.0, 1, 1.0), (90.0, nstp[0], tsmult[0]), (640.0, nstp[1], tsmult[1])])
    flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=300, inner_maximum=300, linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="dis", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=n, ncol=n, delr=d, delc=d, top=1000.0, botm=[940.0, 860.0])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[2.0, 70.0], k33=[0.01, 7.0], cvoptions=[(True, None)])
    flopy.mf6.ModflowGwfic(gwf, strt=[962.0, 961.0])
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], ss=[1e-3, 3e-6], sy=[0.04, 0.2], ss_confined_only=True,
                            steady_state={0: True}, transient={1: True})
    edge = [(i, j) for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    ghb = []
    for i, j in edge:
        e = d * ((i == 0) + (i == n - 1) + (j == 0) + (j == n - 1))
        ghb.append(((1, i, j), 960.0, 6.0 * e))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb)
    flopy.mf6.ModflowGwfrcha(gwf, recharge=5.0 / 12.0 / 365.25)
    rc = lambda x, y: (int((12500.0 - y) // d), int(x // d))
    wel = [((1,) + rc(x, y), -q * model.GPM) for _, x, y, _, q in mk.WELLS]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: wel})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="dis.hds", saverecord=[("HEAD", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    hd = gwf.output.head()
    kk = hd.get_kstpkper()
    pz = (0,) + rc(7062.5, 6187.5)
    pzd = (1,) + rc(7062.5, 6187.5)
    h0, h90, h2 = (hd.get_data(kstpkper=k) for k in kk)
    return {"pz1_dh_ss_ft": round(float(h0[pz] - h0[pzd]), 4), "pz1_dd_90d_ft": round(float(h0[pz] - h90[pz]), 4),
            "pz1_dd_2yr_ft": round(float(h0[pz] - h2[pz]), 4)}


def _one(a):
    n, c = a
    ws = os.path.join(HERE, "verify_runs", n)
    if n == "dis_uniform_125ft":
        return n, dis_model(ws)
    if n == "grid_fine_x3":
        return n, model.run(ws, dict(grid=fine_grid()))
    return n, model.run(ws, c)


def hand_check():
    ws = os.path.join(HERE, "verify_runs", "reference")
    sim, gwf, info = model.build(os.path.join(HERE, "verify_runs", "rebuild"), {})
    g, ncpl = info["g"], info["ncpl"]
    pz = info["obs"]["PZ-1S"]
    hds = flopy.utils.HeadFile(os.path.join(ws, "xfw05.hds"))
    h = hds.get_data(kstpkper=hds.get_kstpkper()[0]).ravel()
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "xfw05.cbc"))
    fja = cbc.get_data(text="FLOW-JA-FACE", kstpkper=cbc.get_kstpkper()[0])[0].ravel()
    p = sum(g["iac"][:pz])
    q_model = None
    for q in range(p + 1, p + g["iac"][pz]):
        if g["ja"][q] - 1 == pz + ncpl:
            q_model = -float(fja[q])
    h1, h2, a = h[pz], h[pz + ncpl], g["area"][pz]
    q_hand = a * (h1 - h2) / ((h1 - 940.0) / 2.0 / 0.01 + 40.0 / 7.0)
    q_constcv = a * (h1 - h2) / (30.0 / 0.01 + 40.0 / 7.0)
    return {"h1_ss": float(h1), "h2_ss": float(h2), "q_down_model_ft3d": q_model,
            "q_down_hand_variablecv_ft3d": float(q_hand), "q_down_if_constant_cv_ft3d": float(q_constcv)}


if __name__ == "__main__":
    vars_ = {"reference": {}, "dt_90_90": dict(nstp=(90, 90), tsmult=(1.05, 1.02)), "grid_fine_x3": {},
             "dis_uniform_125ft": {}}
    with ProcessPoolExecutor(max_workers=4) as ex:
        res = dict(ex.map(_one, vars_.items()))
    ref = res["reference"]
    out = {"runs": res, "max_shift_over_tol": {}, "hand_check": hand_check()}
    for n, v in res.items():
        out["max_shift_over_tol"][n] = {k: round(abs(v[k] - ref[k]) / (t if kind == "abs" else t * abs(ref[k])), 3)
                                        for k, (kind, t) in TOL.items()}
    json.dump(out, open(os.path.join(HERE, "verification.json"), "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))
