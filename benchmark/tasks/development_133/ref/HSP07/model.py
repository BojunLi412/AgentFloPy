"""HSP07 reference: freshwater lens beneath a barrier island (half-island cross-section, GWF + GWT + BUY).
Island x = 0..600 m (x = 0 = island axis, no-flow by symmetry); the aquifer's vertical face at the shoreline (x = 600 m)
is in contact with the sea (CHD at sea level in the last column, inflow at seawater concentration)."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
LX, X_SHORE = 600.0, 600.0
ZTOP, ZBOT, Z_SAND = -1.0, -81.0, -21.0
K_SAND, K_LIME = 15.0, 60.0
KV_RATIO_SAND, KV_RATIO_LIME = 0.1, 0.2
POR, AL, AT, DM = 0.30, 1.0, 0.1, 1.0e-9 * 86400.0
RCH_IN_YR = 14.0
RCH = RCH_IN_YR * 0.0254 / 365.25
CS, RHO_S = 35.0, 1025.0
DRHODC = (RHO_S - 1000.0) / CS


def run(ws, dx=5.0, dz=2.0, dt=15.0, years=150.0, sea_head="hydraulic", ssm_sea=True, rch=RCH, scheme="tvd",
        anis=True):
    ncol, nlay = int(round(LX / dx)), int(round((ZTOP - ZBOT) / dz))
    botm = ZTOP - dz * np.arange(1, nlay + 1)
    zc = ZTOP - dz * (np.arange(nlay) + 0.5)
    xc = (np.arange(ncol) + 0.5) * dx
    kh = np.where(zc > Z_SAND, K_SAND, K_LIME)
    kv = np.where(zc > Z_SAND, K_SAND * KV_RATIO_SAND, K_LIME * KV_RATIO_LIME) if anis else kh
    kh3 = np.repeat(kh[:, None, None], ncol, axis=2)
    kv3 = np.repeat(kv[:, None, None], ncol, axis=2)
    tend = years * 365.25
    sim = flopy.mf6.MFSimulation(sim_name="hsp07", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, int(round(tend / dt)), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    imsf = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-7, inner_dvclose=1e-9,
                                linear_acceleration="bicgstab", filename="gwf.ims")
    sim.register_ims_package(imsf, ["gwf"])
    dis = dict(nlay=nlay, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=ZTOP, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=kh3, k33=kv3, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=1.0e-5, transient=True)
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, DRHODC, 0.0, "gwt", "SALT")])
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(0, 0, j), rch] for j in range(ncol - 1)], pname="rch")
    chd = []
    for k in range(nlay):
        h = 0.0 if sea_head == "hydraulic" else -(RHO_S - 1000.0) / 1000.0 * zc[k]
        chd.append([(k, 0, ncol - 1), h, CS])
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["SALT"], pname="sea")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imst = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-7, inner_dvclose=1e-9,
                                linear_acceleration="bicgstab", filename="gwt.ims")
    sim.register_ims_package(imst, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=CS)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtadv(gwt, scheme=scheme)
    flopy.mf6.ModflowGwtdsp(gwt, alh=AL, ath1=AT, atv=AT, diffc=DM)
    src = [("sea", "AUX", "SALT")] if ssm_sea else []
    flopy.mf6.ModflowGwtssm(gwt, sources=src if src else None)
    nsave = int(round(tend / dt)) // 30
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "FREQUENCY", max(nsave, 1))])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    ucn = flopy.utils.HeadFile(os.path.join(ws, "gwt.ucn"), text="CONCENTRATION")
    times = ucn.get_times()
    def lens_depth(c):
        col = c[:, 0, 0]
        if col.max() < 0.5 * CS:
            return float(-ZBOT)
        i = int(np.argmax(col >= 0.5 * CS))
        if i == 0:
            return float(-zc[0])
        return float(-np.interp(0.5 * CS, [col[i - 1], col[i]], [zc[i - 1], zc[i]]))
    hist = [(t / 365.25, lens_depth(ucn.get_data(totim=t))) for t in times]
    h = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds")).get_data()
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "gwf.cbc"))
    return {"lens_depth_centre_m": hist[-1][1], "head_centre_m": float(h[0, 0, 0]), "_hist": hist}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    hist = ans.pop("_hist")
    print(ans)
    for t, d in hist[::3]:
        print(round(t, 1), round(d, 2))
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=1)
