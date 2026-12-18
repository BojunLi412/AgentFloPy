"""HPK08 reference: nitrate leaching from an irrigated field through a 20-25 m vadose zone (UZF + UZT) to a
municipal supply well (MAW + MWT). Answers: pumped NO3-N at 20 yr and time to first exceed 3 mg/L NO3-N.

trap variants:
  'uzf_ssm'    : no UZT; nitrate attached to UZF infiltration as an auxiliary concentration read by SSM
                 (solute enters the aquifer with the recharge, no vadose-zone solute storage/travel)
  'no3_not_n'  : leachate concentration used as 155 mg/L (as NO3) instead of 35.0 mg/L as N
  'steady_flow': flow simulated as steady state in the pumping/irrigation period (constant stresses), which
                 switches off UZF vadose-zone routing and storage
  'cell_conc'  : report the concentration of the layer-3 well cell instead of the MWT (pumped, flow-weighted) concentration
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
YR = 365.25
IN = 0.0254
GPM = 5.450992


def run(ws, trap=None, refine=1, nstp_per_yr=12, nyears=40.0, ntrailwaves=15, nwavesets=150):
    os.makedirs(ws, exist_ok=True)
    d = 20.0 / refine
    Lx, Ly = 2000.0, 1200.0
    ncol, nrow = int(Lx / d), int(Ly / d)
    top, botm = 120.0, [85.0, 65.0, 30.0]
    xc = (np.arange(ncol) + 0.5) * d
    yc = Ly - (np.arange(nrow) + 0.5) * d
    X, Y = np.meshgrid(xc, yc)
    field = (X > 500) & (X < 900) & (Y > 400) & (Y < 800)
    sim = flopy.mf6.MFSimulation(sim_name="hpk08", sim_ws=ws, exe_name=MF6)
    nstp = int(round(nyears * nstp_per_yr))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=2, perioddata=[(1.0, 1, 1.0), (nyears * YR, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-5, inner_dvclose=1e-7,
                                outer_maximum=200, filename="gwf.ims", pname="imsf")
    sim.register_ims_package(imsf, ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=[20.0, 20.0, 35.0], k33=[2.0, 2.0, 3.5])
    flopy.mf6.ModflowGwfic(gwf, strt=96.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], sy=0.25, ss=1e-5, steady_state={0: True, 1: True} if trap == "steady_flow" else {0: True},
                          transient={} if trap == "steady_flow" else {1: True})
    chd = []
    for k in range(3):
        for i in range(nrow):
            chd.append(((k, i, 0), 98.0))
            chd.append(((k, i, ncol - 1), 94.0))
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="chd")
    # UZF in every top cell
    eps = (2 + 3 * 0.5) / 0.5  # Brooks-Corey lambda = 0.5
    uzpk, uzp0, uzp1 = [], [], []
    n = 0
    bg = 4.0 * IN / YR
    fi = 18.0 * IN / YR
    c_leach = 155.0 if trap == "no3_not_n" else 155.0 * 14.0067 / 62.0049
    for i in range(nrow):
        for j in range(ncol):
            uzpk.append((n, (0, i, j), 1, -1, 0.1, 0.6, 0.05, 0.35, 0.15, eps))
            uzp0.append((n, bg, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
            f = fi if field[i, j] else bg
            uzp1.append((n, f, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, (c_leach if field[i, j] else 0.0)))
            n += 1
    uzp0 = [r[:-1] + (0.0,) for r in uzp0]
    flopy.mf6.ModflowGwfuzf(gwf, nuzfcells=n, ntrailwaves=ntrailwaves, nwavesets=nwavesets, packagedata=uzpk,
                            auxiliary=["CONCENTRATION"], perioddata={0: uzp0, 1: uzp1},
                            budget_filerecord="gwf.uzf.cbc", pname="uzf")
    # supply well at (1310, 610), screened through layers 2 and 3 (85 to 30 m)
    jw = int(np.argmin(np.abs(xc - 1310.0)))
    iw = int(np.argmin(np.abs(yc - 610.0)))
    q = 250.0 * GPM
    flopy.mf6.ModflowGwfmaw(gwf, packagedata=[(0, 0.2, 30.0, 96.0, "THIEM", 2)],
                            connectiondata=[(0, 0, (1, iw, jw), 85.0, 65.0, 0.0, 0.0),
                                            (0, 1, (2, iw, jw), 65.0, 30.0, 0.0, 0.0)],
                            perioddata={0: [(0, "RATE", 0.0)], 1: [(0, "RATE", -q)]},
                            head_filerecord="gwf.maw.hds", budget_filerecord="gwf.maw.cbc", pname="maw")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    imst = flopy.mf6.ModflowIms(sim, complexity="moderate", linear_acceleration="BICGSTAB",
                                outer_dvclose=1e-6, inner_dvclose=1e-8, outer_maximum=100, filename="gwt.ims", pname="imst")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=3, nrow=nrow, ncol=ncol, delr=d, delc=d, top=top, botm=botm)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.30)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, ath1=1.0, ath2=0.1, atv=0.1)  # ath2 = vertical transverse (2026-10-01 fix, review/CHANGES.md)
    if trap == "uzf_ssm":
        flopy.mf6.ModflowGwtssm(gwt, sources=[("uzf", "AUX", "CONCENTRATION")])
    else:
        flopy.mf6.ModflowGwtssm(gwt)
        fper = [(m, "INFILTRATION", c_leach) for m in range(n) if field.ravel()[m]]
        flopy.mf6.ModflowGwtuzt(gwt, flow_package_name="uzf", packagedata=[(m, 0.0) for m in range(n)],
                                uztperioddata={1: fper}, concentration_filerecord="gwt.uzt.ucn",
                                budget_filerecord="gwt.uzt.cbc", pname="uzt")
    flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="maw", packagedata=[(0, 0.0)],
                            concentration_filerecord="gwt.mwt.ucn", budget_filerecord="gwt.mwt.cbc", pname="mwt")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    if not ok or "Normal termination" not in open(os.path.join(ws, "mfsim.lst")).read():
        raise RuntimeError(f"MF6 failed in {ws}")
    if trap == "cell_conc":
        cf = flopy.utils.HeadFile(os.path.join(ws, "gwt.ucn"), text="CONCENTRATION")
        t = np.array(cf.get_times())
        c = np.array([cf.get_data(totim=tt)[2, iw, jw] for tt in t])
    else:
        cf = flopy.utils.HeadFile(os.path.join(ws, "gwt.mwt.ucn"), text="CONCENTRATION")
        t = np.array(cf.get_times())
        c = np.asarray(cf.get_alldata()).reshape(len(t), -1)[:, 0]
    ty = (t - 1.0) / YR  # years since pumping/irrigation start
    c20 = float(np.interp(20.0, ty, c))
    thr = 3.0
    idx = np.where(c > thr)[0]
    if len(idx) == 0:
        texc = float("nan")
    else:
        k = idx[0]
        texc = float(np.interp(thr, [c[k - 1], c[k]], [ty[k - 1], ty[k]])) if k > 0 else float(ty[k])
    return {"pumped_no3n_20yr_mg_per_L": c20, "time_exceed_3mgL_yr": texc, "_cmax": float(c.max()),
            "_c40": float(c[-1])}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    res = run(os.path.join(here, "run"))
    print(res)
    json.dump({k: round(v, 4) for k, v in res.items() if not k.startswith("_")},
              open(os.path.join(here, "answer.json"), "w"), indent=1)
