"""ESP01 reference: brine-saturated confined sandstone strip, BUY + VSC + GWT (uniform brine).
Flow per metre of strip width between two brine-head boundaries."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
L_CENTRES = 1800.0     # m between the two boundary cell centres
B = 22.0               # aquifer thickness, m
K_FW = 3.5             # m/d at reference freshwater (1000 kg/m3, 1.002 mPa s)
C_BRINE = 140.0        # g/L TDS
DRHODC = 0.7           # kg/m3 per g/L
DVISCDC = (1.40 - 1.002) / 140.0   # mPa s per g/L
H_W, H_E = 318.40, 311.90          # brine (hydraulic) heads at the boundary cells, m


def run(ws, ncol=37, use_buy=True, use_vsc=True):
    dx = L_CENTRES / (ncol - 1)
    sim = flopy.mf6.MFSimulation(sim_name="esp01", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-10, inner_dvclose=1e-12,
                               linear_acceleration="bicgstab", filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=-1200.0, botm=-1200.0 - B)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, k=K_FW, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H_E)
    flopy.mf6.ModflowGwfchd(gwf, auxiliary=["TDS"], pname="chd",
                            stress_period_data=[[(0, 0, 0), H_W, C_BRINE], [(0, 0, ncol - 1), H_E, C_BRINE]])
    if use_buy:
        flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, DRHODC, 0.0, "gwt", "TDS")])
    if use_vsc:
        flopy.mf6.ModflowGwfvsc(gwf, viscref=1.002, packagedata=[(0, DVISCDC, 0.0, "gwt", "TDS")])
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", head_filerecord="gwf.hds",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    imt = flopy.mf6.ModflowIms(sim, complexity="simple", linear_acceleration="bicgstab", filename="gwt.ims")
    sim.register_ims_package(imt, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, **dis)
    flopy.mf6.ModflowGwtic(gwt, strt=C_BRINE)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.2)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtssm(gwt, sources=[("chd", "AUX", "TDS")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    chd = gwf.output.budget().get_data(text="CHD")[0]
    q_in = float(chd["q"][chd["q"] > 0].sum())
    return {"flow_m3_per_d_per_m": q_in}


def closed_form():
    rho = 1000.0 + DRHODC * C_BRINE
    mu = 1.002 + DVISCDC * C_BRINE
    return K_FW * (rho / 1000.0) * (1.002 / mu) * B * (H_W - H_E) / L_CENTRES


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans, "closed form", closed_form())
