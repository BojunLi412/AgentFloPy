"""EPK05 reference: free-flowing artesian MAW well near a straight fixed-head (outcrop) boundary.
Answers: steady free-flow discharge (L/s) and water level in the well (m)."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
GPM = 3.785411784e-3 * 1440.0          # m3/d per gpm
K = 30.0 * FT                           # m/d
TOP, BOT = 110.0, 95.0
H0 = 152.0                              # outcrop head (m)
D = 600.0                               # well distance from outcrop (m)
RW = 4.0 * 0.0254                       # well radius (m)
FWELEV = 128.6                          # outlet elevation (m)
FWCOND = 25.0 * GPM / FT                # 25 gpm per ft of head -> m2/d
FWRLEN = 0.5


def spacing(dmin, nfine_half, growth, extent):
    """symmetric-ish 1D spacing: fine cells dmin within +/- nfine_half*dmin, geometric growth outward to extent."""
    out = []
    L = 0.0
    d = dmin
    while L < extent - nfine_half * dmin:
        d = min(d * growth, 200.0)
        out.append(d); L += d
    return out


def run(ws, trap=None, dx=10.0, growth=1.15, far=6000.0):
    fwcond = FWCOND if trap != "fwcond_units" else 25.0
    # columns: west boundary column at x=0 (CHD, width dx), cells to well, fine zone, growth east
    nf = int(round(D / dx))
    xw = [dx] * (2 * nf + 1)                         # uniform from boundary cell to 600 m beyond well
    xe = spacing(dx, 0, growth, far)                 # east growth
    delr = np.array(xw + xe)
    ny_f = int(round(300.0 / dx))
    yn = spacing(dx, 0, growth, far)
    delc = np.array(yn[::-1] + [dx] * (2 * ny_f + 1) + yn)
    nrow, ncol = len(delc), len(delr)
    # well cell: column nf (center at x = nf*dx relative to CHD cell center at 0) -> distance D
    jw = nf
    iw = len(yn) + ny_f
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-9, outer_maximum=200,
                         linear_acceleration="bicgstab")
    g = flopy.mf6.ModflowGwf(sim, modelname="fw", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=nrow, ncol=ncol, delr=delr, delc=delc, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=K)
    flopy.mf6.ModflowGwfic(g, strt=H0)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[((0, i, 0), H0) for i in range(nrow)])
    flopy.mf6.ModflowGwfmaw(g, save_flows=True, flowing_wells=True,
                            head_filerecord="fw.maw.hds", budget_filerecord="fw.maw.cbc",
                            packagedata=[(0, RW, BOT, H0, "THIEM", 1)],
                            connectiondata=[(0, 0, (0, iw, jw), TOP, BOT, 0.0, 0.0)],
                            perioddata={0: [(0, "FLOWING_WELL", FWELEV, fwcond, FWRLEN), (0, "RATE", 0.0)]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="fw.hds", budget_filerecord="fw.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    hw = flopy.utils.HeadFile(os.path.join(ws, "fw.maw.hds"), text="HEAD").get_data().ravel()[0]
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "fw.maw.cbc"))
    fw = cb.get_data(text="FW-RATE")[-1]["q"].sum()   # negative = out of well
    return {"flow_rate_L_per_s": float(-fw * 1000.0 / 86400.0), "well_water_level_m": float(hw),
            "_dx_well": float(delr[jw]), "_ncell": int(nrow * ncol)}


if __name__ == "__main__":
    d = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(d, "run"))
    ans = {k: v for k, v in ans.items() if not k.startswith("_")}
    json.dump(ans, open(os.path.join(d, "answer.json"), "w"), indent=1)
    print(ans)
