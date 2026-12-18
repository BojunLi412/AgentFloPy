"""MHT03 reference: pit thermal energy storage (PTES) cooling by conduction through its liner into the
saturated ground; LAK (watertight lake = pit) + LKE (GWF-GWE). Units: m, days, J, degC.

Conversions: liner conductivity 1.1 W/m/K x 86400; liner thickness 30 cm = 0.30 m;
solid volumetric heat capacity given per kg (0.80 kJ/kg/K = 800 J/kg/K).
"""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))

L, PIT, DEPTH, ZTOT = 90.0, 30.0, 12.0, 26.0
TOP = 0.0
K_AQ = 15.0
POR, RHOS, CS = 0.30, 2650.0, 800.0
KTS_W, KTW_W = 3.0, 0.6
KTF_W, RBTH = 1.1, 0.30
T_PIT0, T_GROUND = 70.0, 10.0
TEND = 180.0
ZOBS = 3.0          # m below pit floor, under the pit centre


def run(ws, dx=2.0, dz=1.0, dt=1.0, ktf=KTF_W * 86400.0, rbthcnd=RBTH, walls=True, cs=CS, tsmult=1.0):
    n = int(round(L / dx)); nl = int(round(ZTOT / dz)); npl = int(round(DEPTH / dz))
    xc = -L / 2 + dx * (np.arange(n) + 0.5)
    inpit = np.abs(xc) < PIT / 2
    botm = TOP - dz * np.arange(1, nl + 1)
    idom = np.ones((nl, n, n), dtype=int)
    for k in range(npl):
        idom[k][np.ix_(inpit, inpit)] = 0
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, int(round(TEND / dt)), tsmult)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", inner_dvclose=1e-8, outer_dvclose=1e-7,
                               linear_acceleration="bicgstab")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=nl, nrow=n, ncol=n, delr=dx, delc=dx, top=TOP, botm=botm, idomain=idom)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfic(gwf, strt=TOP)
    flopy.mf6.ModflowGwfnpf(gwf, k=K_AQ, icelltype=0)
    edge = [(k, i, j) for k in range(nl) for i in range(n) for j in range(n)
            if (i in (0, n - 1) or j in (0, n - 1))]
    flopy.mf6.ModflowGwfchd(gwf, auxiliary="TEMP", stress_period_data=[(c, TOP, T_GROUND) for c in edge], pname="CHD")
    # lake connections: walls (horizontal) and floor (vertical); watertight liner -> bedleak 0
    con = []
    ip = np.where(inpit)[0]
    for k in range(npl):
        for i in ip:
            for j in ip:
                for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    ii, jj = i + di, j + dj
                    if not (inpit[ii] and inpit[jj]) and walls:
                        con.append((0, len(con), (k, ii, jj), "HORIZONTAL", 0.0, 0.0, 0.0, dx / 2, dx))
    for i in ip:
        for j in ip:
            con.append((0, len(con), (npl, i, j), "VERTICAL", 0.0, 0.0, 0.0, 0.0, 0.0))
    flopy.mf6.ModflowGwflak(gwf, pname="LAK", nlakes=1, noutlets=0, ntables=0,
                            packagedata=[(0, TOP, len(con))], connectiondata=con,
                            perioddata=[(0, "STATUS", "CONSTANT"), (0, "STAGE", TOP)], budget_filerecord="gwf.lak.cbc", print_stage=True, save_flows=True,
                            stage_filerecord="gwf.lak.stg")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwe = flopy.mf6.ModflowGwe(sim, modelname="gwe")
    ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="bicgstab", inner_dvclose=1e-7,
                                outer_dvclose=1e-6, outer_maximum=200, inner_maximum=300)
    sim.register_ims_package(ims2, ["gwe"])
    flopy.mf6.ModflowGwedis(gwe, **dis)
    flopy.mf6.ModflowGweic(gwe, strt=T_GROUND)
    flopy.mf6.ModflowGweadv(gwe, scheme="tvd")
    flopy.mf6.ModflowGweest(gwe, porosity=POR, heat_capacity_solid=cs, density_solid=RHOS)
    flopy.mf6.ModflowGwecnd(gwe, ktw=KTW_W * 86400, kts=KTS_W * 86400)
    flopy.mf6.ModflowGwessm(gwe, sources=[("CHD", "AUX", "TEMP")])
    flopy.mf6.ModflowGwelke(gwe, flow_package_name="LAK", pname="LKE", packagedata=[(0, T_PIT0, ktf, rbthcnd)],
                            temperature_filerecord="gwe.lke.bin", budget_filerecord="gwe.lke.cbc", save_flows=True)
    flopy.mf6.ModflowGweoc(gwe, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
    flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    tl = flopy.utils.HeadFile(os.path.join(ws, "gwe.lke.bin"), text="TEMPERATURE", precision="double")
    tpit = float(tl.get_data(totim=tl.get_times()[-1]).ravel()[0])
    T = gwe.output.temperature().get_data()
    zc = TOP - dz * (np.arange(nl) + 0.5)
    zt = TOP - DEPTH - ZOBS
    c = n // 2
    col = 0.25 * (T[:, c - 1, c - 1] + T[:, c, c] + T[:, c - 1, c] + T[:, c, c - 1]) if n % 2 == 0 else T[:, c, c]
    tobs = float(np.interp(-zt, -zc, col))
    return {"pit_temp_180d_C": tpit, "ground_temp_3m_below_floor_180d_C": tobs}


if __name__ == "__main__":
    ans = run(os.path.join(HERE, "model"))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
    print(ans)
