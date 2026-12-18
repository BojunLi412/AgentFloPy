"""XSI06 inputs: the delivered MF6 model of the Harlow Point wellfield (tasks/coverage_94/inputs/XSI06/model/), the pumping
plan (pumping_plan.csv) and the well table (wells.csv).

Run:  python make_inputs.py [explore]

The delivered model (metres, days, chloride in mg/L): DIS 6 x 24 x 36 with an inactive bedrock corner, GWF + BUY +
GWT, three multi-node production wells (MAW + MWT), ocean boundary on the west side, Marsh Creek (RIV, treated as
fresh water with no chloride), inflow from the east and leakage from above.  Its initial condition is the
chloride distribution of 1 January 2025, taken from a 30-year history run made here; as delivered it runs the ten
years 2025-2034 with the pumping rates of 2024.

Planted data problem: in wells.csv the easting and northing of the new well PW-4 are swapped (the northing lies
170 m outside the model area); the text places PW-4 about 550 m east of PW-2, which only the swapped pair matches.
"""
import json
import shutil
import sys
from pathlib import Path

import flopy
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XSI06"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

NLAY, NROW, NCOL, DXY = 6, 24, 36, 50.0
TOP, DZ = -5.0, 5.0
K_BG, K_CH_DEEP, K_CH_SHALLOW = 12.0, 60.0, 25.0
POR = 0.30
CL_SEA, CL_FRESH = 19000.0, 30.0
Q_INFLOW, RECH = 1190.0, 3.0e-4
CREEK_ROW, CREEK_COLS = 4, range(3, 30)                 # zero-based: row 5, columns 4-30
WELLS = {"PW-1": (975.0, 875.0, -600.0), "PW-2": (825.0, 575.0, -700.0), "PW-3": (475.0, 575.0, -450.0)}   # x, y, m3/d
PW4_TRUE = (1375.0, 425.0)                               # east, north (m); listed swapped in wells.csv
SCREEN_LAYS = [2, 3, 4, 5]                               # layers 3-6, -15 to -35 m
RW = 0.15
MONTH = 365.25 / 12.0


def geometry():
    xc = (np.arange(NCOL) + 0.5) * DXY
    yc = (NROW - np.arange(NROW) - 0.5) * DXY            # row 1 is the northern row
    X, Y = np.meshgrid(xc, yc)
    idomain = np.ones((NLAY, NROW, NCOL), dtype=int)
    bedrock = ((X - 1800.0) / 520.0) ** 2 + (Y - 0.0) ** 2 / 380.0 ** 2 < 1.0       # granite high in the south-east corner
    idomain[:, bedrock] = 0
    chan = (np.abs(Y - (575.0 + 0.10 * X)) < 85.0) & (X < 1450.0)                    # buried channel
    k = np.full((NLAY, NROW, NCOL), K_BG)
    k[0:3, chan] = K_CH_SHALLOW
    k[3:6, chan] = K_CH_DEEP
    return xc, yc, X, Y, idomain, k, bedrock, chan


def rc(x, y):
    return int(NROW - 1 - (y // DXY)), int(x // DXY)


def build(ws, c0, cwell0, years=10.0, nstp=120, name="harlow"):
    xc, yc, X, Y, idomain, k, bedrock, chan = geometry()
    sim = flopy.mf6.MFSimulation(sim_name=name, sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(years * 365.25, nstp, 1.0)], time_units="days", start_date_time="2025-01-01")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf_hp", save_flows=True)
    ims_f = flopy.mf6.ModflowIms(sim, filename="gwf_hp.ims", linear_acceleration="BICGSTAB", outer_maximum=300, inner_maximum=500,
                                 outer_dvclose=1e-6, inner_dvclose=1e-7, rcloserecord=[1e-3, "strict"], under_relaxation="DBD",
                                 under_relaxation_theta=0.7, under_relaxation_kappa=0.1, under_relaxation_gamma=0.2,
                                 under_relaxation_momentum=0.0)
    sim.register_ims_package(ims_f, ["gwf_hp"])
    botm = [TOP - DZ * (i + 1) for i in range(NLAY)]
    disk = dict(nlay=NLAY, nrow=NROW, ncol=NCOL, delr=DXY, delc=DXY, top=TOP, botm=botm, idomain=idomain, length_units="meters")
    flopy.mf6.ModflowGwfdis(gwf, **disk)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k / 10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.5)
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, 25.0 / CL_SEA, 0.0, "gwt_hp", "CHLORIDE")])
    sea = [((lay, i, 0), 0.0, float(k[lay, i, 0]) * DZ * DXY / (DXY / 2.0), CL_SEA, 1025.0) for lay in range(NLAY) for i in range(NROW)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=sea, auxiliary=["CHLORIDE", "DENSITY"], pname="OCEAN", maxbound=len(sea))
    east = [(lay, i, NCOL - 1) for lay in range(NLAY) for i in range(NROW) if idomain[lay, i, NCOL - 1] == 1]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(c, Q_INFLOW / len(east), CL_FRESH) for c in east], auxiliary=["CHLORIDE"],
                            pname="INFLOW", maxbound=len(east))
    rch = [((0, i, j), RECH, CL_FRESH) for i in range(NROW) for j in range(NCOL) if idomain[0, i, j] == 1]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["CHLORIDE"], pname="LEAKAGE", maxbound=len(rch))
    riv = []
    for j in CREEK_COLS:
        stage = round(0.20 + 0.40 * (j - CREEK_COLS[0]) / (len(CREEK_COLS) - 1), 3)
        riv.append(((0, CREEK_ROW, j), stage, 80.0, -4.5))          # bed well below any simulated head: always connected
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, pname="CREEK", maxbound=len(riv))
    pk, conn, per = [], [], []
    for n, (wname, (x, y, q)) in enumerate(WELLS.items()):
        i, j = rc(x, y)
        assert idomain[0, i, j] == 1
        pk.append((n, RW, botm[-1], 0.5, "THIEM", len(SCREEN_LAYS), float(cwell0[n]), wname))
        for m, lay in enumerate(SCREEN_LAYS):
            conn.append((n, m, (lay, i, j), TOP - DZ * lay, botm[lay], -999.0, -999.0))
        per.append((n, "rate", q))
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=len(pk), packagedata=pk, connectiondata=conn, perioddata={0: per}, auxiliary=["CHLORIDE"],
                            boundnames=True, pname="PWELLS")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf_hp.hds", budget_filerecord="gwf_hp.cbc", saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt_hp", save_flows=True)
    ims_t = flopy.mf6.ModflowIms(sim, filename="gwt_hp.ims", linear_acceleration="BICGSTAB", outer_maximum=200, inner_maximum=500,
                                 outer_dvclose=1e-3, inner_dvclose=1e-4, rcloserecord=[1e-3, "strict"], under_relaxation="DBD",
                                 under_relaxation_theta=0.7, under_relaxation_kappa=0.1, under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)
    sim.register_ims_package(ims_t, ["gwt_hp"])
    flopy.mf6.ModflowGwtdis(gwt, **disk)
    flopy.mf6.ModflowGwtic(gwt, strt=c0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=10.0, alv=10.0, ath1=1.0, ath2=0.5, atv=0.5, diffc=0.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("OCEAN", "AUX", "CHLORIDE"), ("INFLOW", "AUX", "CHLORIDE"), ("LEAKAGE", "AUX", "CHLORIDE")])
    flopy.mf6.ModflowGwtmwt(gwt, packagedata=[(n, float(cwell0[n]), w) for n, w in enumerate(WELLS)], boundnames=True, pname="PWELLS",
                            flow_package_name="PWELLS", flow_package_auxiliary_name="CHLORIDE")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt_hp.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf_hp", exgmnameb="gwt_hp", filename="harlow.gwfgwt")
    return sim


def run_get(ws, sim):
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    c = flopy.utils.HeadFile(str(Path(ws) / "gwt_hp.ucn"), text="CONCENTRATION").get_data()
    h = flopy.utils.HeadFile(str(Path(ws) / "gwf_hp.hds")).get_data()
    return c, h


def pumping_plan():
    """Monthly volumes in megalitres (ML) for January 2025 ... December 2034."""
    rng = np.random.default_rng(606)
    rows = []
    for m in range(120):
        yr, mo = 2025 + m // 12, m % 12 + 1
        season = 1.0 + 0.45 * np.cos(2 * np.pi * (mo - 1.5) / 12.0)          # summer (southern hemisphere style peak Jan-Feb)
        vals = {}
        vals["PW-1"] = 600.0 * season
        vals["PW-2"] = 760.0 * season
        vals["PW-3"] = 420.0 * season if yr < 2030 else None                 # PW-3 is sealed at the end of 2029
        vals["PW-4"] = 520.0 * season if yr >= 2028 else None                # PW-4 starts in January 2028
        row = {"month": f"{yr}-{mo:02d}"}
        for w, q in vals.items():
            row[w] = None if q is None else round(q * (1 + rng.uniform(-0.06, 0.06)) * MONTH / 1000.0, 2)   # m3/d -> ML per month
        rows.append(row)
    return rows


def main(explore=False):
    xc, yc, X, Y, idomain, k, bedrock, chan = geometry()
    tmp = HERE / "_history"
    c0 = np.full((NLAY, NROW, NCOL), CL_FRESH)
    sim = build(tmp, c0, [CL_FRESH] * 3, years=30.0, nstp=360)
    # the history run needs the well concentrations at its end: add an MWT observation file
    gwt = sim.get_model("gwt_hp")
    gwt.get_package("PWELLS").obs.initialize(filename="gwt_hp.mwt.obs", digits=10, continuous={"mwt_hist.csv": [(f"c{n}", "CONCENTRATION", (n,)) for n in range(3)]})
    c25, h25 = run_get(tmp, sim)
    o = np.genfromtxt(tmp / "mwt_hist.csv", delimiter=",", names=True)
    cw25 = [float(o[f"C{n}"][-1]) for n in range(3)]
    info = {"active_cells_per_layer": int(idomain[0].sum()), "inactive_per_layer": int((idomain[0] == 0).sum()),
            "well_chloride_2025": dict(zip(WELLS, [round(v, 1) for v in cw25])), "head_range": [float(h25[idomain == 1].min()), float(h25[idomain == 1].max())],
            "well_chloride_hist_every_5yr": {w: [round(float(o[f"C{n}"][i]), 1) for i in range(59, 360, 60)] for n, w in enumerate(WELLS)}}
    print(json.dumps(info))
    if explore:
        np.save(HERE / "_c25.npy", c25)
        shutil.rmtree(tmp, ignore_errors=True)
        return
    shutil.rmtree(tmp, ignore_errors=True)
    ws = OUT / "model"
    if ws.exists():
        shutil.rmtree(ws)
    c_ic = np.round(c25, 2)
    c_ic[idomain == 0] = 0.0
    sim = build(ws, c_ic, [round(v, 2) for v in cw25])
    sim.write_simulation(silent=True)
    for p in ws.glob("*.grb"):
        p.unlink()
    rows = pumping_plan()
    hdr = "month,PW-1_ML,PW-2_ML,PW-3_ML,PW-4_ML\n"
    (OUT / "pumping_plan.csv").write_text(hdr + "".join(
        f"{r['month']}," + ",".join("" if r[w] is None else f"{r[w]:.2f}" for w in ("PW-1", "PW-2", "PW-3", "PW-4")) + "\n" for r in rows))
    lines = ["well,easting_m,northing_m,screen_top_m,screen_bottom_m,radius_m,status"]
    for w, (x, y, q) in WELLS.items():
        lines.append(f"{w},{x:.0f},{y:.0f},-15,-35,{RW},existing")
    lines.append(f"PW-4,{PW4_TRUE[1]:.0f},{PW4_TRUE[0]:.0f},-15,-35,{RW},planned")          # swapped on purpose
    lines.append("OW-5,675,575,-30,-35,,observation well (deepest layer)")
    (OUT / "wells.csv").write_text("\n".join(lines) + "\n")
    (HERE / "inputs_info.json").write_text(json.dumps(info, indent=1))
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs size MB", round(size / 1e6, 3), sorted(p.name for p in ws.iterdir()))


if __name__ == "__main__":
    main(explore="explore" in sys.argv)
