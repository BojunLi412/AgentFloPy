"""HHT04 reference: riverbank-filtration well during a summer warm period. SFR + SFE (streambed conduction)
and MAW + MWE (pumped-water temperature), GWF-GWE, 2 layers. Units: m, days, J, degC.

Conversions: river inflow 2.5 m3/s = 216000 m3/d; SFR unit_conversion = 86400 (SI, days);
well 50 L/s = 4320 m3/d; streambed K 2.0e-5 m/s = 1.728 m/d; streambed conductivity 1.8 W/m/K x 86400,
streambed conduction thickness 40 cm = 0.40 m; K upper 1.0e-4 m/s, lower 7.0e-4 m/s.
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

LX, LY = 600.0, 400.0
TOP, BOTM = 10.0, [4.0, -10.0]
KH = [1.0e-4 * 86400.0, 7.0e-4 * 86400.0]
H_S = 7.4                         # south boundary head (all layers)
Y_RIV = 302.5                     # river reach row centre
RWID, RBTH = 15.0, 1.0
RHK = 2.0e-5 * 86400.0
RTP0, SLOPE, MANN = 7.0, 3.0e-4, 0.033
Q_RIV = 2.5 * 86400.0
T_RIV, T_GW = 24.0, 11.0
KTF_W, RBTHCND = 1.8, 0.40
QW = 50.0e-3 * 86400.0
XW, YW = 302.5, 272.5
RW = 0.2
POR, RHOS, CS = 0.25, 2650.0, 860.0
KTS_W, KTW_W = 2.7, 0.6
ALH, ATH = 1.0, 0.1
TIMES = (60.0, 120.0)


def run(ws, dx=5.0, dt=1.0, set_inflow_temp=True, ktf=KTF_W * 86400.0, rbthcnd=RBTHCND, qw=QW,
        report="mwe", unitconv=86400.0, scheme="tvd", rwid=RWID, rhk=RHK):
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    xc = dx * (np.arange(ncol) + 0.5)
    yc = LY - dx * (np.arange(nrow) + 0.5)
    ir = int(np.argmin(abs(yc - Y_RIV)))
    iw, jw = int(np.argmin(abs(yc - YW))), int(np.argmin(abs(xc - XW)))
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TIMES[1], int(round(TIMES[1] / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", newtonoptions="")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", complexity="moderate", inner_dvclose=1e-8,
                               outer_dvclose=1e-7, inner_maximum=1000, outer_maximum=200,
                               linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=2, nrow=nrow, ncol=ncol, delr=dx, delc=dx, top=TOP, botm=BOTM)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=H_S)
    flopy.mf6.ModflowGwfnpf(gwf, k=KH, k33=[k / 10 for k in KH], icelltype=[1, 0])
    chd = [((k, nrow - 1, j), H_S, T_GW) for k in range(2) for j in range(ncol)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=chd, pname="CHD")
    # river: one reach per column along row ir, flowing west -> east
    rlen = dx
    pkd, con = [], []
    for j in range(ncol):
        rtp = RTP0 - SLOPE * xc[j]
        ic = [j] + ([j - 1] if j > 0 else []) + ([-(j + 1)] if j < ncol - 1 else [])
        pkd.append((j, (0, ir, j), rlen, rwid, SLOPE, rtp, RBTH, rhk, MANN, len(ic) - 1, 1.0, 0))
        con.append(tuple(ic))
    flopy.mf6.ModflowGwfsfr(gwf, pname="SFR", nreaches=ncol, packagedata=pkd, connectiondata=con,
                            perioddata=[(0, "INFLOW", Q_RIV)], unit_conversion=unitconv,
                            stage_filerecord="gwf.sfr.stg", budget_filerecord="gwf.sfr.cbc", save_flows=True)
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW", nmawwells=1,
                            packagedata=[(0, RW, BOTM[1], H_S, "THIEM", 2)],
                            connectiondata=[(0, 0, (0, iw, jw), TOP, BOTM[0], 0.0, 0.0),
                                            (0, 1, (1, iw, jw), BOTM[0], BOTM[1], 0.0, 0.0)],
                            perioddata=[(0, "RATE", -qw)], head_filerecord="gwf.maw.hds", save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-5,
                                outer_dvclose=1e-4, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T_GW)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=ALH, ath1=ATH, atv=ATH, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    flopy.mf6.ModflowGwesfe(gwe, flow_package_name="SFR", pname="SFE",
                            packagedata=[(j, T_GW, ktf, rbthcnd) for j in range(ncol)],
                            reachperioddata=[(0, "INFLOW", T_RIV)] if set_inflow_temp else [],
                            temperature_filerecord="gwe.sfe.bin")
    flopy.mf6.ModflowGwemwe(gwe, flow_package_name="MAW", pname="MWE", packagedata=[(0, T_GW, 0.0, 1.0)],
                            temperature_filerecord="gwe.mwe.bin")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "ALL")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    out = {}
    if report == "mwe":
        tf = flopy.utils.HeadFile(os.path.join(ws, "gwe.mwe.bin"), text="TEMPERATURE", precision="double")
        for t in TIMES:
            out[f"pumped_temp_{int(t)}d_C"] = float(tf.get_data(totim=t).ravel()[0])
    else:
        ucn = gwe.output.temperature()
        for t in TIMES:
            out[f"pumped_temp_{int(t)}d_C"] = float(ucn.get_data(totim=t)[int(report[-1]), iw, jw])
    return out


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)
