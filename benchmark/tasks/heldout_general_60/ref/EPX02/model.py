"""EPX02 reference: two GWF models (coarse regional + refined local) joined by a GWF-GWF exchange.

Steady confined strip with uniform leakage recharge, groundwater divide (no flow) on the west edge,
fixed head in the easternmost local column. Graded: head in the westernmost regional column.
Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
# MF6 run folders live outside the project tree (scratch); only small json results are kept in HERE
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))


def trap_out(name, res):
    d = os.path.join(HERE, "traps", name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "trap_answer.json"), "w") as f:
        json.dump(res, f, indent=1)

TOP, BOT = 10.0, -15.0
KW = 6.0                    # regional (west) K, m/d
KE = 3.47e-4 * 86400.0      # local (east) K given as 3.47e-4 m/s -> 29.98 m/d
RCH = 0.4e-3                # 0.4 mm/d -> m/d
HC = 25.0                   # fixed head, easternmost local column
LW, LE, WY = 1600.0, 800.0, 600.0


def build_run(ws, dw=200.0, de=50.0, hwva_mode="child", cl_mode="half"):
    sim = flopy.mf6.MFSimulation(sim_name="epx02", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    ims = flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-10, inner_dvclose=1e-11,
                               inner_maximum=500, linear_acceleration="bicgstab")
    ncw, nrw = int(LW / dw), int(WY / dw)
    nce, nre = int(LE / de), int(WY / de)
    ref = int(round(dw / de))
    reg = flopy.mf6.ModflowGwf(sim, modelname="reg", save_flows=True)
    flopy.mf6.ModflowGwfdis(reg, nlay=1, nrow=nrw, ncol=ncw, delr=dw, delc=dw, top=TOP, botm=BOT,
                            xorigin=0.0, yorigin=0.0)
    flopy.mf6.ModflowGwfnpf(reg, icelltype=0, k=KW)
    flopy.mf6.ModflowGwfic(reg, strt=HC)
    flopy.mf6.ModflowGwfrcha(reg, recharge=RCH)
    flopy.mf6.ModflowGwfoc(reg, head_filerecord="reg.hds", budget_filerecord="reg.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    loc = flopy.mf6.ModflowGwf(sim, modelname="loc", save_flows=True)
    flopy.mf6.ModflowGwfdis(loc, nlay=1, nrow=nre, ncol=nce, delr=de, delc=de, top=TOP, botm=BOT,
                            xorigin=LW, yorigin=0.0)
    flopy.mf6.ModflowGwfnpf(loc, icelltype=0, k=KE)
    flopy.mf6.ModflowGwfic(loc, strt=HC)
    flopy.mf6.ModflowGwfrcha(loc, recharge=RCH)
    flopy.mf6.ModflowGwfchd(loc, stress_period_data=[[(0, i, nce - 1), HC] for i in range(nre)])
    flopy.mf6.ModflowGwfoc(loc, head_filerecord="loc.hds", budget_filerecord="loc.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    exd = []
    for i in range(nrw):
        for k in range(ref):
            hw = de if hwva_mode == "child" else dw
            cl1, cl2 = (dw / 2, de / 2) if cl_mode == "half" else (dw, de)
            exd.append([(0, i, ncw - 1), (0, i * ref + k, 0), 1, cl1, cl2, hw])
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="reg", exgmnameb="loc",
                            nexg=len(exd), exchangedata=exd)
    sim.register_ims_package(ims, ["reg", "loc"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    hr = flopy.utils.HeadFile(os.path.join(ws, "reg.hds")).get_data()[0]
    hl = flopy.utils.HeadFile(os.path.join(ws, "loc.hds")).get_data()[0]
    return {"head_divide_m": float(hr[:, 0].mean()), "head_divide_rowspread": float(np.ptp(hr[:, 0])),
            "head_reg_lastcol": float(hr[:, -1].mean()), "head_loc_firstcol": float(hl[:, 0].mean())}


def closed_form(x, xc=None):
    """Continuous 1-D solution: q = R x, divide at x=0, h = HC at x = xc (cell centre of CHD column)."""
    b = TOP - BOT
    T1, T2 = KW * b, KE * b
    xc = LW + LE - 25.0 if xc is None else xc
    return HC + RCH * (xc ** 2 - LW ** 2) / (2 * T2) + RCH * (LW ** 2 - x ** 2) / (2 * T1)


def single_model(ws, d=50.0):
    """Alternative formulation: one 1-row DIS model with variable DELR (8 x 200 m then 16 x 50 m),
    i.e. the same cell centres along x without any exchange (flow is uniform in y)."""
    sim = flopy.mf6.MFSimulation(sim_name="one", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-10, inner_dvclose=1e-11, inner_maximum=500)
    g = flopy.mf6.ModflowGwf(sim, modelname="one")
    delr = np.r_[np.full(int(LW / 200.0), 200.0), np.full(int(LE / d), d)]
    nc = len(delr)
    flopy.mf6.ModflowGwfdis(g, nlay=1, nrow=1, ncol=nc, delr=delr, delc=WY, top=TOP, botm=BOT)
    xc = np.cumsum(delr) - delr / 2
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=np.where(xc < LW, KW, KE))
    flopy.mf6.ModflowGwfic(g, strt=HC)
    flopy.mf6.ModflowGwfrcha(g, recharge=RCH)
    flopy.mf6.ModflowGwfchd(g, stress_period_data=[[(0, 0, nc - 1), HC]])
    flopy.mf6.ModflowGwfoc(g, head_filerecord="one.hds", saverecord=[("HEAD", "ALL")])
    sim.write_simulation(silent=True); sim.run_simulation(silent=True)
    h = flopy.utils.HeadFile(os.path.join(ws, "one.hds")).get_data()[0, 0]
    return float(np.interp(100.0, xc, h)), float(xc[-1])


if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary": build_run(os.path.join(WORK, "primary")),
               "closed_form_x100": closed_form(100.0)}
        h1, xc = single_model(os.path.join(WORK, "single"), d=50.0)
        out["single_model_variable_delr_x100"] = h1
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        ws = os.path.join(WORK, "traps", "hwva_parent_width")
        r = build_run(ws, hwva_mode="parent")
        trap_out(os.path.basename(ws), r); print("hwva", r)
        ws = os.path.join(WORK, "traps", "x_cl_full_width")
        r = build_run(ws, cl_mode="full")
        trap_out(os.path.basename(ws), r); print("cl full", r)
    else:
        r = build_run(os.path.join(WORK, "primary"))
        print(r, closed_form(100.0))
        json.dump({"head_divide_m": r["head_divide_m"]}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
