"""HSP05 reference: nested parent (50 m) / child (10 m) GWF + GWT models joined by GWF-GWF and GWT-GWT exchanges.
Source pond in the child; two-layer MAW supply well in the parent; linear sorption + first-order decay (both phases).
Answer: flow-weighted concentration in the pumped water."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NR, NC, D = 40, 50, 50.0                 # parent: x 0..2500, y 0..2000 (row 0 north)
CR0, CC0, NRP, NCP, RF = 16, 10, 8, 10, 5   # child replaces parent rows 16-23, cols 10-19, 5x refinement
DC = D / RF
TOP, BOTM = 20.0, [0.0, -25.0]
KH, KV = [30.0, 10.0], [3.0, 1.0]
H_W, H_E = 28.0, 16.0
RCH = 0.20 / 365.25
POND = (600.0, 640.0, 1120.0, 1160.0)   # x0, x1, y0, y1
POND_LEAK, POND_C = 0.05, 50.0          # m/d, mg/L
WELL = (1825.0, 1025.0, 10.0)           # x, y (cell centre), L/s (both layers, MAW)
POR, AL, AT = 0.25, 10.0, 1.0
ATV = 0.1                               # vertical transverse dispersivity (text) -> MF6 ATH2 (and ATV)
RHOB, KD = 1.8, 0.15                    # g/cm3, mL/g
HALF = 5.0 * 365.25
YEARS = 15.0


def exchange_list():
    """parent cell <-> child cell connections on the child perimeter, both layers: (cellidm1, cellidm2, ihc, cl1, cl2,
    hwva, angldegx, cdist)"""
    exd = []
    nrc, ncc = NRP * RF, NCP * RF
    for k in range(2):
        for i in range(nrc):
            for j in range(ncc):
                pi, pj = CR0 + i // RF, CC0 + j // RF
                if i == 0:
                    exd.append([(k, pi - 1, pj), (k, i, j), 1, D / 2, DC / 2, DC, 270.0, D / 2 + DC / 2])
                if i == nrc - 1:
                    exd.append([(k, pi + 1, pj), (k, i, j), 1, D / 2, DC / 2, DC, 90.0, D / 2 + DC / 2])
                if j == 0:
                    exd.append([(k, pi, pj - 1), (k, i, j), 1, D / 2, DC / 2, DC, 0.0, D / 2 + DC / 2])
                if j == ncc - 1:
                    exd.append([(k, pi, pj + 1), (k, i, j), 1, D / 2, DC / 2, DC, 180.0, D / 2 + DC / 2])
    return exd


def run(ws, deactivate=True, gwtgwt=True, kd=KD * 1.0e-3, decay_sorbed=None, dt=10.0, scheme="tvd", ath2=ATV):
    """ath2: MF6 ATH2 = vertical spreading for horizontal flow (the text's "vertical transverse 0.1 m"); None leaves
    it unset so MF6 defaults it to ATH1 (the pre-2026-10-01 reference, now a trap)."""
    lam = np.log(2.0) / HALF
    dsorb = lam if decay_sorbed is None else decay_sorbed
    tend = YEARS * 365.25
    sim = flopy.mf6.MFSimulation(sim_name="hsp05", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, int(round(tend / dt)), 1.0)])
    imsf = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-10,
                                linear_acceleration="bicgstab", filename="flow.ims")
    imst = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-8, inner_dvclose=1e-10,
                                linear_acceleration="bicgstab", filename="tran.ims")
    nrc, ncc = NRP * RF, NCP * RF
    idom = np.ones((2, NR, NC), int)
    if deactivate:
        idom[:, CR0:CR0 + NRP, CC0:CC0 + NCP] = 0
    specs = {"p": dict(nrow=NR, ncol=NC, delr=D, delc=D, idomain=idom),
             "c": dict(nrow=nrc, ncol=ncc, delr=DC, delc=DC, xorigin=CC0 * D, yorigin=2000.0 - (CR0 + NRP) * D)}
    m = {}
    for g, sp in specs.items():
        f = flopy.mf6.ModflowGwf(sim, modelname=f"gwf_{g}", save_flows=True)
        dis = dict(nlay=2, top=TOP, botm=BOTM, **sp)
        flopy.mf6.ModflowGwfdis(f, **dis)
        flopy.mf6.ModflowGwfnpf(f, k=KH, k33=KV, icelltype=0)
        flopy.mf6.ModflowGwfic(f, strt=21.0)
        flopy.mf6.ModflowGwfoc(f, budget_filerecord=f"gwf_{g}.cbc", head_filerecord=f"gwf_{g}.hds",
                               saverecord=[("BUDGET", "LAST"), ("HEAD", "LAST")])
        t = flopy.mf6.ModflowGwt(sim, modelname=f"gwt_{g}")
        flopy.mf6.ModflowGwtdis(t, **dis)
        flopy.mf6.ModflowGwtic(t, strt=0.0)
        flopy.mf6.ModflowGwtmst(t, porosity=POR, sorption="linear", bulk_density=RHOB * 1000.0, distcoef=kd,
                                first_order_decay=True, decay=lam, decay_sorbed=dsorb)
        flopy.mf6.ModflowGwtadv(t, scheme=scheme)
        dsp = dict(alh=AL, ath1=AT, atv=ATV)
        if ath2 is not None:
            dsp["ath2"] = ath2
        flopy.mf6.ModflowGwtdsp(t, **dsp)
        flopy.mf6.ModflowGwtoc(t, concentration_filerecord=f"gwt_{g}.ucn", saverecord=[("CONCENTRATION", "ALL")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=f"gwf_{g}", exgmnameb=f"gwt_{g}",
                                filename=f"{g}.gwfgwt")
        m[g] = (f, t)
    fp, tp = m["p"]
    fc, tc = m["c"]
    chd = [[(k, i, 0), H_W] for k in range(2) for i in range(NR)] + [[(k, i, NC - 1), H_E] for k in range(2) for i in range(NR)]
    flopy.mf6.ModflowGwfchd(fp, stress_period_data=chd)
    flopy.mf6.ModflowGwfrcha(fp, recharge=RCH)
    # child recharge: natural everywhere, plus pond leakage carrying the solute on the pond footprint
    rch = []
    for i in range(nrc):
        for j in range(ncc):
            x, y = CC0 * D + (j + 0.5) * DC, 2000.0 - CR0 * D - (i + 0.5) * DC
            inpond = POND[0] < x < POND[1] and POND[2] < y < POND[3]
            rch.append([(0, i, j), RCH + (POND_LEAK if inpond else 0.0), POND_C if inpond else 0.0])
    flopy.mf6.ModflowGwfrch(fc, stress_period_data=rch, auxiliary=["CONC"], pname="rch_c")
    wx, wy, wq = WELL
    wi, wj = int((2000.0 - wy) // D), int(wx // D)
    flopy.mf6.ModflowGwfmaw(fp, pname="supply", packagedata=[(0, 0.15, BOTM[1], 21.0, "THIEM", 2)],
                            connectiondata=[(0, 0, (0, wi, wj), TOP, BOTM[0], 0.0, 0.0),
                                            (0, 1, (1, wi, wj), BOTM[0], BOTM[1], 0.0, 0.0)],
                            perioddata=[(0, "RATE", -wq * 86.4)], save_flows=True)
    flopy.mf6.ModflowGwtssm(tp)
    flopy.mf6.ModflowGwtssm(tc, sources=[("rch_c", "AUX", "CONC")])
    exd = exchange_list()
    flopy.mf6.ModflowGwfgwf(sim, exgmnamea="gwf_p", exgmnameb="gwf_c", nexg=len(exd), exchangedata=exd,
                            auxiliary=["ANGLDEGX", "CDIST"], filename="flow.gwfgwf")
    if gwtgwt:
        flopy.mf6.ModflowGwtgwt(sim, exgmnamea="gwt_p", exgmnameb="gwt_c", gwfmodelname1="gwf_p",
                                gwfmodelname2="gwf_c", nexg=len(exd), exchangedata=exd, adv_scheme=scheme,
                                auxiliary=["ANGLDEGX", "CDIST"], filename="tran.gwtgwt")
    sim.register_ims_package(imsf, ["gwf_p", "gwf_c"])
    sim.register_ims_package(imst, ["gwt_p", "gwt_c"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    # flow-weighted concentration: connection flows (steady flow) x cell concentrations
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf_p.cbc"))
    mawq = cbc.get_data(text="MAW")[0]
    nodes = mawq["node"] - 1
    q = -mawq["q"]          # positive = aquifer -> well
    ucn = flopy.utils.HeadFile(os.path.join(ws, "gwt_p.ucn"), text="CONCENTRATION")
    times = np.array(ucn.get_times())
    fw, l1 = [], []
    for t in times:
        c = ucn.get_data(totim=t).ravel()
        fw.append(float((q * c[nodes]).sum() / q.sum()))
        l1.append(float(c[nodes[0]]))
    fw, l1 = np.array(fw) * 1000.0, np.array(l1) * 1000.0
    def t_exceed(c, lim=5.0):
        if c.max() < lim:
            return float("inf")
        i = int(np.argmax(c >= lim))
        return float(np.interp(lim, c[i - 1:i + 1], times[i - 1:i + 1]) / 365.25)
    out = {"fw_conc_pumped_year15_ug_per_L": float(np.interp(15 * 365.25, times, fw)),
           "time_pumped_exceeds_5ug_per_L_yr": t_exceed(fw),
           "_layer1_conc_year15": float(np.interp(15 * 365.25, times, l1)), "_layer1_time5": t_exceed(l1)}
    out["_q_split"] = (q / q.sum()).tolist()
    return out


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=1)
