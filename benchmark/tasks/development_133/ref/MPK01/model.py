"""MPK01 reference: transient pumping from a multi-aquifer well screened in an upper sand (full) and the top
8 m of a lower gravelly sand, separated by a blank-cased silt aquitard. Drilling-mud damaged zone around the
borehole (CUMULATIVE conductance = formation Thiem loss + skin loss).
Answers: well-bore water level after 2 days and fraction of the discharge supplied by the lower sand."""
import json, os
import numpy as np
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
# hydrostratigraphy (m above datum)
TOPA, BOTA = 50.0, 38.0          # upper sand
BOTB = 34.0                      # silt aquitard 38-34
BOTC = 14.0                      # lower gravelly sand 34-14
SCRC = 26.0                      # screen bottom in lower sand (screened 34-26)
KA, KVA, SSA = 8.0, 0.8, 2.0e-5
KB, KVB, SSB = 0.05, 0.005, 1.0e-4
KC, KVC, SSC = 35.0, 5.0, 1.0e-5
H0 = 61.5                        # static head, all units
RW = 10.0 * 0.0254 / 2.0         # 10-in borehole diameter -> radius
SKIN_T = 0.05                    # damaged-zone thickness beyond borehole wall (m)
KSKIN = 1.2                      # m/d
Q = 18.0 * 86.4                  # 18 L/s -> m3/d
TEND = 2.0                       # days


def grid1d(dmin, nfine, growth, extent, dmax=500.0):
    """half-axis spacing: nfine cells of dmin then geometric growth to extent"""
    out = [dmin] * nfine
    L = dmin * nfine + dmin / 2
    d = dmin
    while L < extent:
        d = min(d * growth, dmax)
        out.append(d); L += d
    return out


def layers(nA, nC1, nC2, trap=None):
    """returns list of (top,bot,unit) sublayers"""
    lay = []
    def split(t, b, n, u):
        e = np.linspace(t, b, n + 1)
        for k in range(n):
            lay.append((e[k], e[k + 1], u))
    split(TOPA, BOTA, nA, "A")
    split(BOTA, BOTB, 1, "B")
    if trap == "one_layer_C":
        split(BOTB, BOTC, 1, "C")
    else:
        split(BOTB, SCRC, nC1, "C")
        split(SCRC, BOTC, nC2, "C")
    return lay


def run(ws, trap=None, dx=2.0, growth=1.2, extent=12000.0, nA=3, nC1=4, nC2=6, nstp=40, tsmult=1.15):
    rw = RW if trap != "diameter_as_radius" else 2 * RW
    rs = rw + SKIN_T
    condeqn = {"thiem": "THIEM", "skin_only": "SKIN"}.get(trap, "CUMULATIVE")
    half = grid1d(dx, 2, growth, extent)
    delr = np.array(half[::-1] + [dx] + half)
    n = len(delr); ic = len(half)
    lay = layers(nA, nC1, nC2, trap)
    nlay = len(lay)
    top = lay[0][0]; botm = [l[1] for l in lay]
    kh = [{"A": KA, "B": KB, "C": KC}[l[2]] for l in lay]
    kv = [{"A": KVA, "B": KVB, "C": KVC}[l[2]] for l in lay]
    ss = [{"A": SSA, "B": SSB, "C": SSC}[l[2]] for l in lay]
    sim = flopy.mf6.MFSimulation(sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="days", nper=1, perioddata=[(TEND, nstp, tsmult)])
    flopy.mf6.ModflowIms(sim, complexity="moderate", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         linear_acceleration="bicgstab", outer_maximum=100, inner_maximum=300)
    g = flopy.mf6.ModflowGwf(sim, modelname="mw", save_flows=True)
    flopy.mf6.ModflowGwfdis(g, nlay=nlay, nrow=n, ncol=n, delr=delr, delc=delr, top=top, botm=botm)
    flopy.mf6.ModflowGwfnpf(g, icelltype=0, k=np.array(kh)[:, None, None] * np.ones((nlay, n, n)),
                            k33=np.array(kv)[:, None, None] * np.ones((nlay, n, n)))
    flopy.mf6.ModflowGwfsto(g, iconvert=0, ss=np.array(ss)[:, None, None] * np.ones((nlay, n, n)), sy=0.0,
                            transient={0: True})
    flopy.mf6.ModflowGwfic(g, strt=H0)
    conns = []
    for k, (t, b, u) in enumerate(lay):
        if u == "A":
            conns.append((k, t, b, KSKIN))
        elif u == "C" and t > SCRC + 1e-9:  # screened part of lower sand (34-26)
            conns.append((k, t, max(b, SCRC), KSKIN))
    cd = [(0, i, (k, ic, ic), t, b, ks, rs) for i, (k, t, b, ks) in enumerate(conns)]
    flopy.mf6.ModflowGwfmaw(g, save_flows=True, head_filerecord="mw.maw.hds", budget_filerecord="mw.maw.cbc",
                            packagedata=[(0, rw, BOTC, H0, condeqn, len(cd))], connectiondata=cd,
                            perioddata={0: [(0, "RATE", -Q)]})
    flopy.mf6.ModflowGwfoc(g, head_filerecord="mw.hds", budget_filerecord="mw.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, "MF6 failed"
    hfile = flopy.utils.HeadFile(os.path.join(ws, "mw.maw.hds"), text="HEAD")
    hw = hfile.get_data(totim=hfile.get_times()[-1]).ravel()[0]
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "mw.maw.cbc"))
    rec = cb.get_data(text="GWF")[-1]
    q = np.asarray(rec["q"]); node2 = np.asarray(rec["node2"]) - 1
    kk = node2 // (n * n)
    qC = sum(q[i] for i in range(len(q)) if lay[kk[i]][2] == "C")
    frac = qC / q.sum()
    if trap == "cell_head":
        h = flopy.utils.HeadFile(os.path.join(ws, "mw.hds")).get_data()
        hw = h[conns[0][0], ic, ic]
    return {"well_water_level_m": float(hw), "lower_sand_fraction": float(frac)}


if __name__ == "__main__":
    d = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(d, "run"))
    json.dump(ans, open(os.path.join(d, "answer.json"), "w"), indent=1)
    print(ans)
