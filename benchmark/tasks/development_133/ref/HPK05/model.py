"""HPK05 reference: abandoned multi-aquifer well (MAW, no pumping) short-circuits perchlorate from an upper sand
into a lower gravel aquifer; MWT carries solute through the bore (GWF-GWT).

trap variants:
  'diameter_as_radius' : MAW radius set to the 8-inch casing diameter (0.2032 m), pack outer radius 8+3 inch
  'thiem_no_pack'      : CONDEQN THIEM (filter-pack losses ignored)
  'no_mwt'             : no MWT package in GWT (bore water not carried as solute)
  'cell_head'          : report the head of the upper screened cell instead of the well-bore head
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
FT = 0.3048
YR = 365.25
INCH = 0.0254


def run(ws, trap=None, refine=1, dt_d=30.4375, nyears=10.0):
    os.makedirs(ws, exist_ok=True)
    Lx, Ly = 1200.0, 800.0
    d = 10.0 / refine
    ncol, nrow = int(Lx / d), int(Ly / d)
    top = 48.0
    botm = [30.0, 20.0, -5.0]
    k = [40.0 * FT, 0.03, 150.0 * FT]
    k33 = [4.0 * FT, 1.0e-4, 15.0 * FT]
    por = [0.30, 0.45, 0.25]
    xw, yw = 405.0, 405.0
    xm, ym = 555.0, 405.0
    sim = flopy.mf6.MFSimulation(sim_name="hpk05", sim_ws=ws, exe_name=MF6)
    nstp = int(round(nyears * YR / dt_d))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(nyears * YR, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=200,
                                filename="gwf.ims", pname="imsf")
    sim.register_ims_package(imsf, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k33)
    flopy.mf6.ModflowGwfic(gwf, strt=[50.0, 46.0, 42.0])
    flopy.mf6.ModflowGwfsto(gwf, steady_state={0: True})
    chd = []
    for i in range(nrow):
        chd.append(((0, i, 0), 51.0, 60.0))
        chd.append(((0, i, ncol - 1), 49.0, 0.0))
        chd.append(((2, i, 0), 45.0, 0.0))
        chd.append(((2, i, ncol - 1), 39.0, 0.0))
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["CONCENTRATION"], stress_period_data=chd, pname="chd")
    # well and monitoring cells: centres at (405,405) and (555,405) for d = 10 m and d = 10/3 m
    xc = (np.arange(ncol) + 0.5) * d
    yc = Ly - (np.arange(nrow) + 0.5) * d
    jw = int(np.argmin(np.abs(xc - xw)))
    iw = int(np.argmin(np.abs(yc - yw)))
    jm = int(np.argmin(np.abs(xc - xm)))
    im = int(np.argmin(np.abs(yc - ym)))
    if trap == "diameter_as_radius":
        rw, rs = 8 * INCH, 11 * INCH
    else:
        rw, rs = 4 * INCH, 7 * INCH
    condeqn = "THIEM" if trap == "thiem_no_pack" else "CUMULATIVE"
    pk = [(0, rw, -5.0, 45.0, condeqn, 2)]
    cn = [(0, 0, (0, iw, jw), 48.0, 30.0, 0.1, rs), (0, 1, (2, iw, jw), 20.0, -5.0, 150.0, rs)]
    flopy.mf6.ModflowGwfmaw(gwf, packagedata=pk, connectiondata=cn, perioddata={0: [(0, "RATE", 0.0)]},
                            head_filerecord="gwf.maw.hds", budget_filerecord="gwf.maw.cbc", pname="maw")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, complexity="moderate", linear_acceleration="BICGSTAB",
                                outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=200, filename="gwt.ims", pname="imst")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=[60.0, 0.0, 0.0])
    flopy.mf6.ModflowGwtmst(gwt, porosity=por)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=5.0, ath1=0.5, atv=0.05)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("chd", "AUX", "CONCENTRATION")])
    if trap != "no_mwt":
        flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="maw", packagedata=[(0, 60.0)],
                                concentration_filerecord="gwt.mwt.ucn", budget_filerecord="gwt.mwt.cbc", pname="mwt")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok or "Normal termination" not in open(os.path.join(ws, "mfsim.lst")).read():
        raise RuntimeError(f"MF6 failed in {ws}")
    hw = float(flopy.utils.HeadFile(os.path.join(ws, "gwf.maw.hds"), text="HEAD").get_data().ravel()[0])
    h = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds")).get_data()
    mb = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.maw.cbc"))
    g = mb.get_data(text="GWF")[-1]
    qdown = float(g["q"][g["q"] > 0].sum())  # MAW budget: positive = from aquifer into well
    c = flopy.utils.HeadFile(os.path.join(ws, "gwt.ucn"), text="CONCENTRATION")
    cm = float(c.get_data(totim=c.get_times()[-1])[2, im, jm])
    head_out = float(h[0, iw, jw]) if trap == "cell_head" else hw
    return {"bore_downflow_m3_per_d": qdown, "wellbore_head_m": head_out, "conc_mw_10yr_ug_per_L": cm,
            "_h_L1": float(h[0, iw, jw]), "_h_L3": float(h[2, iw, jw]), "_q_conn": [float(x) for x in g["q"]]}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    res = run(os.path.join(here, "run"))
    print(res)
    json.dump({k: round(v, 4) for k, v in res.items() if not k.startswith("_")},
              open(os.path.join(here, "answer.json"), "w"), indent=1)
