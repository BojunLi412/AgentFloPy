"""HHT01 reference: single-well ATES push-pull cycle (inject warm, store, recover) with MAW + MWE in a
confined aquifer between conductive clay layers (GWF-GWE, 3 stress periods). Units: m, days, J, degC.

Conversions: 30 m3/h = 720 m3/d; aquifer K 2.9e-4 m/s = 25.056 m/d; 0.85 kJ/kg/K = 850 J/kg/K;
W/m/K x 86400. Produced-water temperature = MWE well temperature (flow-weighted over the 4 screened
layers). Recovered energy = sum over recovery steps of Q*rho_w*c_w*(T_mwe - 11 degC)*dt, in MWh (3.6e9 J).
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

BOTM = [-5.0, -10.0, -15.0, -20.0, -25.0, -30.0, -35.0, -40.0]
AQ = [2, 3, 4, 5]              # zero-based aquifer layers (-10 to -30 m)
K_AQ, K_CL = 2.9e-4 * 86400.0, 1.0e-3
POR_AQ, POR_CL = 0.30, 0.45
KTS_AQ, KTS_CL, KTW = 2.8, 1.6, 0.6
RHOS, CS = 2650.0, 850.0
ALH, ATH = 1.0, 0.1
Q = 30.0 * 24.0
RW = 0.15
T0, TINJ = 11.0, 18.0
PER = [(120.0, "inject"), (60.0, "rest"), (120.0, "recover")]


def make_spacing(dmin, growth, half):
    """symmetric spacing: 1 central cell of dmin, then cells growing by `growth` to reach `half`."""
    d, s = [], dmin / 2
    w = dmin
    while s < half:
        w = min(w * growth, 25.0) if len(d) >= 10 else dmin
        d.append(w)
        s += w
    return np.array(d[::-1] + [dmin] + d)


def run(ws, dmin=2.0, growth=1.15, dt=2.0, q=Q, recover_sign=-1.0, mwe_rate=True, report="mwe", e_ref=T0,
        wpk=86400.0, scheme="tvd", half=300.0):
    delr = make_spacing(dmin, growth, half)
    n = len(delr)
    c = n // 2
    nl = len(BOTM)
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=3,
                          perioddata=[(L, int(round(L / dt)), 1.0) for L, _ in PER])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-9, outer_dvclose=1e-8,
                               inner_maximum=1000, outer_maximum=100, linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=nl, nrow=n, ncol=n, delr=delr, delc=delr, top=0.0, botm=BOTM)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    k = np.array([K_AQ if l in AQ else K_CL for l in range(nl)])
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=k, k33=k / 10.0, icelltype=0)
    edge = [(l, i, j) for l in AQ for i in range(n) for j in range(n) if i in (0, n - 1) or j in (0, n - 1)]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=[(e, 0.0, T0) for e in edge], pname="CHD")
    con = [(0, ic, (l, c, c), BOTM[l - 1], BOTM[l], 0.0, 0.0) for ic, l in enumerate(AQ)]
    rates = {"inject": q, "rest": 0.0, "recover": recover_sign * q}
    flopy.mf6.ModflowGwfmaw(gwf, pname="MAW", nmawwells=1, packagedata=[(0, RW, BOTM[AQ[-1]], 0.0, "THIEM", len(AQ))],
                            connectiondata=con,
                            perioddata={p: [(0, "RATE", rates[kind])] for p, (_, kind) in enumerate(PER)})
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-5,
                                outer_dvclose=1e-4, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T0)
    flopy.mf6.ModflowGweadv(gwe, scheme=scheme)
    por = np.array([POR_AQ if l in AQ else POR_CL for l in range(nl)])
    kts = np.array([KTS_AQ if l in AQ else KTS_CL for l in range(nl)])
    por3 = por[:, None, None] * np.ones((nl, n, n))
    kts3 = kts[:, None, None] * np.ones((nl, n, n))
    flopy.mf6.ModflowGweest(gwe, porosity=por3, heat_capacity_solid=CS, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, alh=ALH, ath1=ATH, atv=ATH, ktw=KTW * wpk, kts=kts3 * wpk)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    per = {0: [(0, "RATE", TINJ)]} if mwe_rate else {}
    flopy.mf6.ModflowGwemwe(gwe, flow_package_name="MAW", pname="MWE", packagedata=[(0, T0, 0.0, 1.0)],
                            mweperioddata=per, temperature_filerecord="gwe.mwe.bin")
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "ALL")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    t0rec = PER[0][0] + PER[1][0]
    if report == "mwe":
        tf = flopy.utils.HeadFile(os.path.join(ws, "gwe.mwe.bin"), text="TEMPERATURE", precision="double")
        times = np.array(tf.get_times())
        temps = np.array([tf.get_data(totim=t).ravel()[0] for t in times])
    else:  # aquifer cell at the well in a given layer, e.g. "cell2"
        ucn = gwe.output.temperature()
        times = np.array(ucn.get_times())
        temps = np.array([ucn.get_data(totim=t)[int(report[4:]), c, c] for t in times])
    m = times > t0rec + 1e-6
    dts = np.diff(np.r_[t0rec, times[m]])
    e = np.sum(q * 1000.0 * 4184.0 * (temps[m] - e_ref) * dts) / 3.6e9
    return {"produced_temp_end_C": float(temps[m][-1]), "recovered_energy_MWh": float(e)}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)
