"""MSP03 reference: regional parent model (100 m) + locally refined child model (20 m) joined by a GWF-GWF exchange.
Steady state, confined, recharge on both models, wellfield in the child."""
import json, os, sys
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
NR, NC, D = 30, 40, 100.0                    # parent: x 0..4000, y 0..3000, row 0 at the north (y = 3000)
CR0, CC0, NREF = 10, 15, 5                   # child replaces parent rows 10-19, cols 15-24 (x 1500-2500, y 1000-2000)
NCH = 10 * NREF
DC = D / NREF                                # 20 m
TOP, BOT = 30.0, -20.0
K_BG, K_CH = 4.0, 25.0                       # background / paleochannel (1900 <= x <= 2300) K, m/d
RCH = 0.220 / 365.25                         # 220 mm/yr
H_RIVER, H_LAKE, C_LAKE = 20.0, 24.0, 150.0
WELLS = {"W1": (1830.0, 1430.0, 25.0), "W2": (2110.0, 1690.0, 15.0)}   # x, y, L/s
MW1 = (1790.0, 1470.0)


def kfield(xc):
    return np.where((xc >= 1900.0) & (xc <= 2300.0), K_CH, K_BG)


def child_rc(x, y, y_from_top=True):
    col = int((x - CC0 * D) // DC)
    y_north, y_south = 3000.0 - CR0 * D, 3000.0 - (CR0 + 10) * D   # 2000, 1000
    # correct: child row 0 is the northern row; trap variant counts rows from the south edge
    row = int((y_north - y) // DC) if y_from_top else int((y - y_south) // DC)
    return row, col


def exchange_list():
    exd = []
    for i in range(NCH):
        for j in range(NCH):
            pi, pj = CR0 + i // NREF, CC0 + j // NREF
            if i == 0:
                exd.append([(0, pi - 1, pj), (0, i, j), 1, D / 2, DC / 2, DC])
            if i == NCH - 1:
                exd.append([(0, pi + 1, pj), (0, i, j), 1, D / 2, DC / 2, DC])
            if j == 0:
                exd.append([(0, pi, pj - 1), (0, i, j), 1, D / 2, DC / 2, DC])
            if j == NCH - 1:
                exd.append([(0, pi, pj + 1), (0, i, j), 1, D / 2, DC / 2, DC])
    return exd


def run(ws, deactivate_overlap=True, child_rch=True, y_from_top=True):
    sim = flopy.mf6.MFSimulation(sim_name="msp03", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-8, inner_dvclose=1e-10,
                         linear_acceleration="bicgstab")
    # parent
    p = flopy.mf6.ModflowGwf(sim, modelname="parent", save_flows=True)
    idom = np.ones((1, NR, NC), int)
    if deactivate_overlap:
        idom[0, CR0:CR0 + 10, CC0:CC0 + 10] = 0
    flopy.mf6.ModflowGwfdis(p, nlay=1, nrow=NR, ncol=NC, delr=D, delc=D, top=TOP, botm=BOT, idomain=idom)
    xcp = (np.arange(NC) + 0.5) * D
    flopy.mf6.ModflowGwfnpf(p, k=np.tile(kfield(xcp), (NR, 1)), icelltype=0)
    flopy.mf6.ModflowGwfic(p, strt=22.0)
    flopy.mf6.ModflowGwfchd(p, stress_period_data=[[(0, i, 0), H_RIVER] for i in range(NR)])
    flopy.mf6.ModflowGwfghb(p, stress_period_data=[[(0, i, NC - 1), H_LAKE, C_LAKE] for i in range(NR)], pname="lake")
    flopy.mf6.ModflowGwfrcha(p, recharge=RCH)
    flopy.mf6.ModflowGwfoc(p, head_filerecord="parent.hds", budget_filerecord="parent.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    # child
    c = flopy.mf6.ModflowGwf(sim, modelname="child", save_flows=True)
    flopy.mf6.ModflowGwfdis(c, nlay=1, nrow=NCH, ncol=NCH, delr=DC, delc=DC, top=TOP, botm=BOT,
                            xorigin=CC0 * D, yorigin=3000.0 - (CR0 + 10) * D)
    xcc = CC0 * D + (np.arange(NCH) + 0.5) * DC
    flopy.mf6.ModflowGwfnpf(c, k=np.tile(kfield(xcc), (NCH, 1)), icelltype=0)
    flopy.mf6.ModflowGwfic(c, strt=22.0)
    wel = []
    for name, (x, y, q) in WELLS.items():
        r, cc = child_rc(x, y, y_from_top)
        wel.append([(0, r, cc), -q * 86.4])
    flopy.mf6.ModflowGwfwel(c, stress_period_data=wel)
    if child_rch:
        flopy.mf6.ModflowGwfrcha(c, recharge=RCH)
    flopy.mf6.ModflowGwfoc(c, head_filerecord="child.hds", saverecord=[("HEAD", "ALL")])
    exd = exchange_list()
    flopy.mf6.ModflowGwfgwf(sim, exgmnamea="parent", exgmnameb="child", nexg=len(exd), exchangedata=exd)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, ws
    hc = c.output.head().get_data()[0]
    r, cc = child_rc(*MW1)
    ghb = p.output.budget().get_data(text="GHB")[0]
    return {"head_MW1_m": float(hc[r, cc]), "lake_seepage_m3_per_d": float(ghb["q"].sum())}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans)
