"""HPX02 reference: landfill leachate plume crossing from a regional model into a refined local model
(GWF-GWF + GWT-GWT exchanges, two GWF-GWT exchanges, one simulation). Linear sorption.
Graded: flow-weighted concentration in the water pumped by a 2-layer supply well at 15 years and the
time at which it first exceeds 10 mg/L.
Run: python model.py | --verify | --traps
"""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

YR = 365.25
LX, LY, XI = 4000.0, 2000.0, 2400.0       # interface at x = 2400
ELEV = [30.0, 10.0, -20.0]
KH = [10.0, 40.0]                          # m/d
KV = [1.0, 4.0]
POR = [0.25, 0.20]
RHOB = 1.70                                # g/cm3 -> 1700 kg/m3
KD = 0.10                                  # L/kg -> 1e-4 m3/kg
H_W, H_E = 44.0, 36.0
C_BG = 0.0                                 # mg/L in regional inflow (west boundary)
XRIV, RIV_STAGE, RIV_BOT, RIV_COND, C_RIV = 2825.0, 38.9, 37.0, 500.0, 9.0   # losing stream (local model, layer 1)
RCH = 150.0e-3 / YR                        # 150 mm/yr, clean
SRC = (1600.0, 2000.0, 800.0, 1200.0)     # landfill footprint
RCH_SRC = 600.0e-3 / YR                    # 600 mm/yr through the landfill
C_SRC = 700.0                              # mg/L
ALH, ATH = 20.0, 2.0
XW, YW = 3025.0, 1025.0                    # supply well (local model), screened in both layers
QW = 1800.0                                # m3/d total
NYEARS = 20


def build_run(ws, dr=200.0, dl=50.0, ssm_riv=True, hwva_parent=False, kd_unconverted=False, nstep_per_yr=12,
              scheme="TVD", exg_adv_default=False):
    rr = int(round(dr / dl))
    sim = flopy.mf6.MFSimulation(sim_name="hpx02", sim_ws=ws, exe_name=MF6)
    nstp = NYEARS * nstep_per_yr
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(NYEARS * YR, nstp, 1.0)], time_units="days")
    imsf = flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10,
                                inner_maximum=500, linear_acceleration="bicgstab", filename="gwf.ims")
    imst = flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-7, inner_dvclose=1e-8,
                                inner_maximum=500, linear_acceleration="bicgstab", filename="gwt.ims")
    T = [k * (ELEV[i] - ELEV[i + 1]) for i, k in enumerate(KH)]
    qlay = [QW * t / sum(T) for t in T]
    models = {}
    for name, x0, x1, d in (("up", 0.0, XI, dr), ("dn", XI, LX, dl)):
        nc, nr = int((x1 - x0) / d), int(LY / d)
        xc = x0 + (np.arange(nc) + 0.5) * d
        yc = LY - (np.arange(nr) + 0.5) * d
        X, Y = np.meshgrid(xc, yc)
        botm = [np.full((nr, nc), z) for z in ELEV[1:]]
        g = flopy.mf6.ModflowGwf(sim, modelname=f"gwf_{name}", save_flows=True)
        flopy.mf6.ModflowGwfdis(g, nlay=2, nrow=nr, ncol=nc, delr=d, delc=d, top=ELEV[0], botm=botm,
                                xorigin=x0, yorigin=0.0)
        flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=KH, k33=KV, save_specific_discharge=True, save_saturation=True)
        flopy.mf6.ModflowGwfic(g, strt=38.0)
        insrc = (X > SRC[0]) & (X < SRC[1]) & (Y > SRC[2]) & (Y < SRC[3])
        rch = [[(0, i, j), RCH_SRC if insrc[i, j] else RCH, C_SRC if insrc[i, j] else 0.0]
               for i in range(nr) for j in range(nc)]
        flopy.mf6.ModflowGwfrch(g, stress_period_data=rch, auxiliary=["CONCENTRATION"], pname="rch")
        if name == "up":
            chd = [[(k, i, 0), H_W, C_BG] for k in range(2) for i in range(nr)]
        else:
            chd = [[(k, i, nc - 1), H_E, 0.0] for k in range(2) for i in range(nr)]
        flopy.mf6.ModflowGwfchd(g, stress_period_data=chd, auxiliary=["CONCENTRATION"], pname="chd")
        if name == "dn":
            jr = int((XRIV - x0) // d)
            flopy.mf6.ModflowGwfriv(g, stress_period_data=[[(0, i, jr), RIV_STAGE, RIV_COND * d / 50.0, RIV_BOT, C_RIV]
                                                           for i in range(nr)], auxiliary=["CONCENTRATION"], pname="riv")
            iw, jw = int((LY - YW) // d), int((XW - x0) // d)
            flopy.mf6.ModflowGwfwel(g, stress_period_data=[[(k, iw, jw), -qlay[k]] for k in range(2)], pname="wel")
        flopy.mf6.ModflowGwfoc(g, head_filerecord=f"gwf_{name}.hds", budget_filerecord=f"gwf_{name}.cbc",
                               saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
        t = flopy.mf6.ModflowGwt(sim, modelname=f"gwt_{name}", save_flows=True)
        flopy.mf6.ModflowGwtdis(t, nlay=2, nrow=nr, ncol=nc, delr=d, delc=d, top=ELEV[0], botm=botm,
                                xorigin=x0, yorigin=0.0)
        flopy.mf6.ModflowGwtic(t, strt=0.0)
        flopy.mf6.ModflowGwtadv(t, scheme=scheme)
        flopy.mf6.ModflowGwtdsp(t, alh=ALH, ath1=ATH, ath2=ATH, atv=ATH)
        kd = KD * (1.0 if kd_unconverted else 1.0e-3)       # L/kg -> m3/kg
        flopy.mf6.ModflowGwtmst(t, porosity=POR, sorption="linear", bulk_density=RHOB * 1000.0, distcoef=kd)
        srcs = [("rch", "AUX", "CONCENTRATION"), ("chd", "AUX", "CONCENTRATION")]
        if name == "dn" and ssm_riv:
            srcs.append(("riv", "AUX", "CONCENTRATION"))
        flopy.mf6.ModflowGwtssm(t, sources=srcs)
        flopy.mf6.ModflowGwtoc(t, concentration_filerecord=f"gwt_{name}.ucn", budget_filerecord=f"gwt_{name}.cbc",
                               saverecord=[("CONCENTRATION", "ALL"), ("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea=f"gwf_{name}", exgmnameb=f"gwt_{name}",
                                filename=f"{name}.gwfgwt")
        models[name] = (g, t, nc, nr)
    # interface connections (same geometry for GWF-GWF and GWT-GWT)
    ncu, nru = models["up"][2], models["up"][3]
    exd = []
    for k in range(2):
        for i in range(nru):
            for s in range(rr):
                yp = LY - (i + 0.5) * dr
                yl = LY - (i * rr + s + 0.5) * dl
                cdist = float(np.hypot(dr / 2 + dl / 2, yp - yl))
                exd.append([(k, i, ncu - 1), (k, i * rr + s, 0), 1, dr / 2, dl / 2, dr if hwva_parent else dl,
                            0.0, cdist])
    flopy.mf6.ModflowGwfgwf(sim, exgtype="GWF6-GWF6", exgmnamea="gwf_up", exgmnameb="gwf_dn",
                            auxiliary=["ANGLDEGX", "CDIST"],
                            nexg=len(exd), exchangedata=exd, filename="up_dn.gwfgwf")
    kwx = {} if exg_adv_default else {"adv_scheme": scheme.lower()}
    flopy.mf6.ModflowGwtgwt(sim, exgtype="GWT6-GWT6", exgmnamea="gwt_up", exgmnameb="gwt_dn",
                            auxiliary=["ANGLDEGX", "CDIST"],
                            gwfmodelname1="gwf_up", gwfmodelname2="gwf_dn",
                            nexg=len(exd), exchangedata=exd, filename="up_dn.gwtgwt", **kwx)
    sim.register_ims_package(imsf, ["gwf_up", "gwf_dn"])
    sim.register_ims_package(imst, ["gwt_up", "gwt_dn"])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    nc, nr = models["dn"][2], models["dn"][3]
    iw, jw = int((LY - YW) // dl), int((XW - XI) // dl)
    ucn = flopy.utils.HeadFile(os.path.join(ws, "gwt_dn.ucn"), text="CONCENTRATION")
    times = np.array(ucn.get_times())
    c = np.array([[ucn.get_data(totim=tt)[k, iw, jw] for k in range(2)] for tt in times])
    cfw = (c[:, 0] * qlay[0] + c[:, 1] * qlay[1]) / QW
    cari = c.mean(axis=1)
    t15 = 15.0 * YR
    out = {"conc_pumped_15yr_mg_per_L": float(np.interp(t15, times, cfw)),
           "time_exceed_10_mg_per_L_yr": None, "arith_mean_15yr": float(np.interp(t15, times, cari)),
           "c_layers_15yr": [float(np.interp(t15, times, c[:, k])) for k in range(2)], "q_layers": qlay}
    above = np.where(cfw >= 10.0)[0]
    if len(above):
        k = above[0]
        t0 = times[k - 1] if k > 0 else 0.0
        c0 = cfw[k - 1] if k > 0 else 0.0
        out["time_exceed_10_mg_per_L_yr"] = float((t0 + (10.0 - c0) / (cfw[k] - c0) * (times[k] - t0)) / YR)
    above = np.where(cari >= 10.0)[0]
    if len(above):
        k = above[0]
        out["arith_time_exceed_10_yr"] = float((times[k - 1] + (10.0 - cari[k - 1]) / (cari[k] - cari[k - 1]) * (times[k] - times[k - 1])) / YR)
    return out


KEYS = ("conc_pumped_15yr_mg_per_L", "time_exceed_10_mg_per_L_yr")

if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary": build_run(os.path.join(WORK, "primary")),
               "dt_half": build_run(os.path.join(WORK, "dthalf"), nstep_per_yr=24),
               "grid_up100_dn25": build_run(os.path.join(WORK, "fine"), dr=100.0, dl=25.0)}
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("riv_inflow_missing_from_ssm", build_run(os.path.join(WORK, "t1"), ssm_riv=False))
        trap_out("exchange_hwva_parent_width", build_run(os.path.join(WORK, "t2"), hwva_parent=True))
        trap_out("kd_L_per_kg_not_converted", build_run(os.path.join(WORK, "t3"), kd_unconverted=True))
        trap_out("gwtgwt_adv_scheme_left_default_upstream", build_run(os.path.join(WORK, "t5"), exg_adv_default=True))
        r = build_run(os.path.join(WORK, "primary"))
        trap_out("arithmetic_mean_of_layer_concentrations",
                 {"conc_pumped_15yr_mg_per_L": r["arith_mean_15yr"], "time_exceed_10_mg_per_L_yr": r.get("arith_time_exceed_10_yr")})
    else:
        r = build_run(os.path.join(WORK, "primary"))
        print(r)
        json.dump({k: r[k] for k in KEYS}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
