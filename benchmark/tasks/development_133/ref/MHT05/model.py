"""MHT05 reference: open-loop cooling doublet (production + reinjection) with MAW + MWE in a two-layer
aquifer (GWF-GWE). Produced-water temperature is the MWE well temperature (flow-weighted over both
screened layers). Units: m, days, J, degC.

Conversions: 45 m3/h = 1080 m3/d; K lower 4.6e-4 m/s = 39.744 m/d; K upper 9.0e-5 m/s = 7.776 m/d.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY = 600.0, 400.0
TOP, MID, BOT = 0.0, -10.0, -22.0
K1, K2 = 9.0e-5 * 86400.0, 4.6e-4 * 86400.0
H_W, H_E = 5.0, 5.3           # weak regional flow from east (injection side) to west (production side)
Q = 45.0 * 24.0
R_W = 0.15
XP, XI, YW = 252.5, 342.5, 202.5   # production / injection wells (cell centres), 90 m apart
POR, RHOS, CS = 0.30, 2650.0, 820.0
KTS_W, KTW_W = 2.6, 0.6
ALH, ATH = 1.0, 0.1
T0, TINJ = 12.0, 20.0
TIMES = (365.0, 1095.0)


def run(ws, dx=5.0, dt=5.0, q=Q, mwe_rate=True, report="mwe", scheme="tvd"):
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    xc = dx * (np.arange(ncol) + 0.5)
    yc = LY - dx * (np.arange(nrow) + 0.5)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    nstp = int(round(TIMES[1] / dt))
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TIMES[1], nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-9, outer_dvclose=1e-8,
                               inner_maximum=1000, outer_maximum=100, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=2, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=[MID, BOT])
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=H_W)
    flopy.mf6.ModflowGwfnpf(gwf, k=[K1, K2], k33=[K1, K2], icelltype=0)
    chd = [((k, i, 0), H_W, T0) for k in range(2) for i in range(nrow)] + \
          [((k, i, ncol - 1), H_E, T0) for k in range(2) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    iw = int(np.argmin(abs(yc - YW)))
    jp, ji = int(np.argmin(abs(xc - XP))), int(np.argmin(abs(xc - XI)))
    pkd = [(0, R_W, BOT, H_W, "THIEM", 2), (1, R_W, BOT, H_W, "THIEM", 2)]
    con = [(0, 0, (0, iw, jp), TOP, MID, 0.0, 0.0), (0, 1, (1, iw, jp), MID, BOT, 0.0, 0.0),
           (1, 0, (0, iw, ji), TOP, MID, 0.0, 0.0), (1, 1, (1, iw, ji), MID, BOT, 0.0, 0.0)]
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW", nmawwells=2, packagedata=pkd, connectiondata=con,
                            perioddata=[(0, "RATE", -q), (1, "RATE", q)], budget_filerecord="gwf.maw.cbc",
                            head_filerecord="gwf.maw.hds")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwf.maw.save_flows = True
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-5,
                                outer_dvclose=1e-4, outer_maximum=200, inner_maximum=300,
                                print_option="SUMMARY")
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=ALH, ath1=ATH, atv=ATH, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    per = [(1, "RATE", TINJ)] if mwe_rate else []
    flopy.mf6.ModflowGwemwe(gwe, flow_package_name="MAW", pname="MWE", packagedata=[(0, T0, 0.0, 1.0), (1, T0, 0.0, 1.0)],
                            mweperioddata=per, temperature_filerecord="gwe.mwe.bin")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "ALL")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    out = {}
    if report == "mwe":
        tf = flopy.utils.HeadFile(os.path.join(ws, "gwe.mwe.bin"), text="TEMPERATURE", precision="double")
        for t, name in zip(TIMES, ("1yr", "3yr")):
            out[f"produced_temp_{name}_C"] = float(tf.get_data(totim=t).ravel()[0])
    else:   # read a single aquifer cell at the production well (layer index in report, e.g. "cell0")
        k = int(report[-1])
        ucn = gwe.output.temperature()
        for t, name in zip(TIMES, ("1yr", "3yr")):
            out[f"produced_temp_{name}_C"] = float(ucn.get_data(totim=t)[k, iw, jp])
    return out


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)
