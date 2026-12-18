"""EPK03 reference: lined irrigation reservoir, steady stage controlled by a sharp-crested weir (MF6 LAK)."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
CFS = 0.3048 ** 3          # m3/s per cfs
INYR = 0.0254 / 365.25     # m/d per in/yr
P = dict(
    qin_cfs=2.2, rain_in_yr=38.0, evap_in_yr=52.0,
    L=600.0, W=400.0, floor=100.0, crest=103.2, crest_len_ft=1.5,
)


def run(ws, trap=None, cell=50.0):
    os.makedirs(ws, exist_ok=True)
    ncol, nrow = int(round(P["L"] / cell)), int(round(P["W"] / cell))
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-9)
    g = flopy.mf6.ModflowGwf(sim, modelname="res")
    # one-layer dummy aquifer beneath the lined floor (no exchange through the liner)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=nrow, ncol=ncol, delr=cell, delc=cell, top=P["floor"], botm=P["floor"] - 10)
    flopy.mf6.ModflowGwfnpf(g, k=1.0)
    flopy.mf6.ModflowGwfic(g, strt=95.0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[((0, i, j), 95.0) for i in range(nrow) for j in range(ncol)])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="res.hds", budget_filerecord="res.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    conn = []
    for i in range(nrow):
        for j in range(ncol):
            conn.append((0, len(conn), (0, i, j), "VERTICAL", 0.0, 0.0, 0.0, 0.0, 0.0))
    kw = {} if trap == "no_time_conversion" else {"time_conversion": 86400.0}
    flopy.mf6.ModflowGwflak(
        g, nlakes=1, noutlets=1, packagedata=[(0, P["crest"], len(conn))], connectiondata=conn,
        outlets=[(0, 0, -1, "WEIR", P["crest"], P["crest_len_ft"] * 0.3048, 0.0, 0.0)],
        stage_filerecord="res.lak.stg", budget_filerecord="res.lak.cbc",
        perioddata=[(0, "INFLOW", P["qin_cfs"] * CFS * 86400.0), (0, "RAINFALL", P["rain_in_yr"] * INYR),
                    (0, "EVAPORATION", P["evap_in_yr"] * INYR)], **kw)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok:
        raise RuntimeError("MF6 failed")
    stage = float(flopy.utils.HeadFile(os.path.join(ws, "res.lak.stg"), text="STAGE").get_data().ravel()[0])
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "res.lak.cbc"))
    ext = cb.get_data(text="EXT-OUTFLOW")[-1]["q"].sum()   # m3/d, negative = out of lake
    return {"reservoir_stage_m": stage, "weir_outflow_L_per_s": float(-ext) / 86400.0 * 1000.0}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=2)
    print(ans)
