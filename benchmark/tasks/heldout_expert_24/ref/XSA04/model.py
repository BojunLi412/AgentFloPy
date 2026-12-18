"""XSA04 reference: Cottonwood Creek stream depletion (CHF-GWF, MF6 develop build).

Builds the coupled channel-flow (CHF, DISV1D) and groundwater (GWF, DIS) model in any consistent
unit system (default ft + days), runs a no-pumping baseline and the pumped scenario, and writes answer.json.
All task data are in US units; the builder converts them.  Trap variants are switched by keyword options.
"""
import json, os, shutil, subprocess, sys
import numpy as np
import pandas as pd
import flopy
from flopy.utils.gridintersect import GridIntersect
from shapely.geometry import LineString, Point

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA04"))
NIGHTLY = "/opt/agentflopy/envs/mf6-develop/mf6"
FT3_PER_ACFT = 43560.0
GPM_TO_CFS = 0.133680556 / 60.0          # 1 US gal = 0.133680556 ft3

# ---------------- task data (US units) ----------------
P = dict(
    nrow=20, ncol=42, cell=500.0, top=4880.0, bot1=4790.0, bot2=4690.0,
    kh1=120.0, kv1=12.0, kh2=60.0, kv2=6.0, sy1=0.15, ss1=1.0e-5, ss2=5.0e-6,
    rech_in_yr=5.0,
    ghb_w_head=4861.0, ghb_e_head=4836.0, ghb_cond=1500.0,      # ft, ft, ft2/d (each cell, both layers)
    z_up=4858.0, bed_slope=0.0008, n=0.035,
    xs_width=38.0, xs_bottom=18.0, xs_depth=5.0,                 # trapezoid: 18 ft base, 2H:1V, 5 ft banks
    kbed=1.5, bthick=2.0,                                         # ft/d, ft
    well_xy=(10250.0, 3250.0), well_lay=2, well_gpm=1500.0,
    gauge_xy=None,                                                # set below
    ndays=120,
)

def sec_per_tunit(tunit):
    return {"days": 86400.0, "seconds": 1.0, "hours": 3600.0}[tunit]


def creek_reaches(cell=500.0, nrow=20, ncol=42, straight=False):
    """Intersect the creek centerline with the GWF grid -> ordered reaches (downstream order)."""
    gj = json.load(open(os.path.join(INP, "creek_centerline.geojson")))
    line = LineString(gj["features"][0]["geometry"]["coordinates"])
    mg = flopy.discretization.StructuredGrid(delc=np.full(nrow, cell), delr=np.full(ncol, cell))
    res = GridIntersect(mg).intersect(line, geo_dataframe=False)
    pieces = []
    for r in res:
        g = r["ixshapes"]
        assert g.geom_type == "LineString"
        s0 = line.project(Point(g.coords[0])); s1 = line.project(Point(g.coords[-1]))
        coords = list(g.coords)
        if s1 < s0:
            coords = coords[::-1]; s0, s1 = s1, s0
        pieces.append((s0, s1, tuple(int(v) for v in r["cellids"]), coords))
    pieces.sort()
    reaches = []
    schord = 0.0
    for k, (s0, s1, cid, coords) in enumerate(pieces):
        L = s1 - s0
        if straight:   # trap: each reach drawn as a straight chord between its end points
            L = float(np.hypot(coords[-1][0] - coords[0][0], coords[-1][1] - coords[0][1]))
            coords = [coords[0], coords[-1]]
            s0, s1 = schord, schord + L
            schord += L
        reaches.append(dict(s0=s0, s1=s1, smid=0.5 * (s0 + s1), cellid=cid, coords=coords, length=L))
    return line, reaches


def write(path, txt):
    with open(path, "w") as f:
        f.write(txt)


def build(ws, units=("ft", "days"), pump=True, nstp=120, cell=500.0, refine=1,
          lconv_override=None, tconv_override=None, zdg_compensate=True,
          cfact_area=False, straight=False, bedleak_factor=1.0, ts_method="stepwise",
          steady_ic=True, write_only=False, ims_kw=None):
    lunit, tunit = units
    fL = 1.0 if lunit == "ft" else 0.3048          # ft -> model length
    spt = sec_per_tunit(tunit)                      # seconds per model time unit
    fT = 86400.0 / spt                              # days -> model time units
    nrow, ncol = P["nrow"] * refine, P["ncol"] * refine
    cell = P["cell"] / refine
    if os.path.exists(ws):
        shutil.rmtree(ws)
    os.makedirs(ws)
    line, reaches = creek_reaches(cell=cell, nrow=nrow, ncol=ncol, straight=straight)
    nr = len(reaches)

    # ---------------- GWF (flopy) ----------------
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=ws, exe_name=NIGHTLY)
    if steady_ic:
        perdata = [(1.0 * fT, 1, 1.0), (P["ndays"] * fT, nstp, 1.0)]
    else:   # trap: no initial steady state, transient from uniform heads
        perdata = [(P["ndays"] * fT, nstp, 1.0)]
    flopy.mf6.ModflowTdis(sim, nper=len(perdata), perioddata=perdata, time_units=tunit)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions=None)
    flopy.mf6.ModflowGwfdis(gwf, nlay=2, nrow=nrow, ncol=ncol, delr=cell * fL, delc=cell * fL,
                            top=P["top"] * fL, botm=[P["bot1"] * fL, P["bot2"] * fL],
                            length_units="feet" if lunit == "ft" else "meters")
    kfac = fL / fT   # ft/d -> model L/T
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0], k=[P["kh1"] * kfac, P["kh2"] * kfac],
                            k33=[P["kv1"] * kfac, P["kv2"] * kfac], save_specific_discharge=False)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0], sy=[P["sy1"], 0.0], ss=[P["ss1"] / fL, P["ss2"] / fL],
                            steady_state={0: True} if steady_ic else None, transient={1: True} if steady_ic else {0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=4850.0 * fL)
    rch = P["rech_in_yr"] / 12.0 / 365.25 * kfac
    flopy.mf6.ModflowGwfrcha(gwf, recharge=rch)
    ghb = []
    for k in range(2):
        for i in range(nrow):
            ghb.append([(k, i, 0), P["ghb_w_head"] * fL, P["ghb_cond"] / refine * fL * fL / fT])
            ghb.append([(k, i, ncol - 1), P["ghb_e_head"] * fL, P["ghb_cond"] / refine * fL * fL / fT])
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: ghb})
    if pump:
        wx, wy = P["well_xy"]
        wi = int((P["nrow"] * P["cell"] - wy) // cell); wj = int(wx // cell)
        q = -P["well_gpm"] * GPM_TO_CFS * 86400.0 * fL ** 3 / fT
        spd = {0: [], 1: [[(P["well_lay"] - 1, wi, wj), q]]} if steady_ic else {0: [[(P["well_lay"] - 1, wi, wj), q]]}
        flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    ims = dict(print_option="SUMMARY", complexity="complex",
               outer_dvclose=1e-5 * fL, outer_maximum=400, under_relaxation="dbd",
               inner_maximum=300, inner_dvclose=1e-7 * fL, rcloserecord=[1.0 * fL ** 3 / fT, "strict"],
               linear_acceleration="bicgstab", backtracking_number=0)
    if ims_kw is not None:
        ims = ims_kw
    flopy.mf6.ModflowIms(sim, filename="sim.ims", **ims)
    sim.write_simulation(silent=True)

    # ---------------- CHF (written directly) ----------------
    write(f"{ws}/mfsim.nam", f"""BEGIN options
END options
BEGIN timing
  TDIS6  sim.tdis
END timing
BEGIN models
  GWF6  gwf.nam  gwf
  CHF6  chf.nam  creek
END models
BEGIN exchanges
  CHF6-GWF6  chf.exg  creek  gwf
END exchanges
BEGIN solutiongroup 1
  IMS6  sim.ims  gwf creek
END solutiongroup
""")
    write(f"{ws}/chf.nam", """BEGIN options
  SAVE_FLOWS
END options
BEGIN packages
  DISV1D6  chf.disv1d  disv1d
  DFW6     chf.dfw     dfw
  CXS6     chf.cxs     cxs
  IC6      chf.ic      ic
  STO6     chf.sto     sto
  FLW6     chf.flw     flw
  ZDG6     chf.zdg     zdg
  OC6      chf.oc      oc
END packages
""")
    # vertices: shared end points between consecutive reaches
    verts = []
    vidx = {}
    def vid(xy):
        key = (round(xy[0], 4), round(xy[1], 4))
        if key not in vidx:
            verts.append(key); vidx[key] = len(verts)
        return vidx[key]
    cells = []
    for r in reaches:
        ids = [vid(c) for c in r["coords"]]
        # remove consecutive duplicates
        ids2 = [ids[0]] + [b for a, b in zip(ids[:-1], ids[1:]) if b != a]
        cells.append(ids2)
    for a, b in zip(cells[:-1], cells[1:]):
        assert a[-1] == b[0], "consecutive reaches must share a vertex"
    bots = [P["z_up"] - P["bed_slope"] * r["smid"] for r in reaches]
    s = "BEGIN options\n  LENGTH_UNITS %s\nEND options\n" % ("feet" if lunit == "ft" else "meters")
    s += f"BEGIN dimensions\n  NODES {nr}\n  NVERT {len(verts)}\nEND dimensions\n"
    s += "BEGIN griddata\n  WIDTH\n    CONSTANT %.6f\n  BOTTOM\n    INTERNAL\n" % (P["xs_width"] * fL)
    s += "".join(f"      {b * fL:.6f}\n" for b in bots)
    s += "  IDOMAIN\n    CONSTANT 1\nEND griddata\n"
    s += "BEGIN vertices\n" + "".join(f"  {i+1} {x * fL:.6f} {y * fL:.6f}\n" for i, (x, y) in enumerate(verts)) + "END vertices\n"
    s += "BEGIN cell1d\n" + "".join(f"  {i+1} 0.5 {len(c)} " + " ".join(str(v) for v in c) + "\n" for i, c in enumerate(cells)) + "END cell1d\n"
    write(f"{ws}/chf.disv1d", s)
    lconv = 3.28081 if lunit == "ft" else 1.0
    tconv = spt
    if lconv_override is not None: lconv = lconv_override
    if tconv_override is not None: tconv = tconv_override
    opts = "  SAVE_FLOWS\n"
    if lconv is not False: opts += f"  LENGTH_CONVERSION {lconv}\n"
    if tconv is not False: opts += f"  TIME_CONVERSION {tconv}\n"
    write(f"{ws}/chf.dfw", f"BEGIN options\n{opts}END options\nBEGIN griddata\n  MANNINGSN\n    CONSTANT {P['n']}\n  IDCXS\n    CONSTANT 1\nEND griddata\n")
    W = P["xs_width"]; b = P["xs_bottom"]; h = P["xs_depth"]
    x1 = (W - b) / 2.0 / W
    write(f"{ws}/chf.cxs", f"""BEGIN options
END options
BEGIN dimensions
  NSECTIONS 1
  NPOINTS 4
END dimensions
BEGIN packagedata
  1 4
END packagedata
BEGIN crosssectiondata
  1 0.0 {h * fL:.6f} 1.0
  1 {x1:.8f} 0.0 1.0
  1 {1.0 - x1:.8f} 0.0 1.0
  1 1.0 {h * fL:.6f} 1.0
END crosssectiondata
""")
    write(f"{ws}/chf.ic", "BEGIN griddata\n  STRT\n    INTERNAL\n" + "".join(f"      {(bb + 1.0) * fL:.6f}\n" for bb in bots) + "END griddata\n")
    if steady_ic:
        write(f"{ws}/chf.sto", "BEGIN options\nEND options\nBEGIN period 1\n  STEADY-STATE\nEND period 1\nBEGIN period 2\n  TRANSIENT\nEND period 2\n")
    else:
        write(f"{ws}/chf.sto", "BEGIN options\nEND options\nBEGIN period 1\n  TRANSIENT\nEND period 1\n")
    df = pd.read_csv(os.path.join(INP, "cottonwood_inflow_2025.csv"))
    q = df["mean_flow_cfs"].values * fL ** 3 * spt          # cfs -> model L3/T
    t0 = 1.0 if steady_ic else 0.0
    ts = ([(0.0, q[0])] if steady_ic else []) + [((k + t0) * fT, q[k]) for k in range(len(q))] + [((len(q) + t0) * fT, q[-1])]
    write(f"{ws}/chf.flw.ts", "BEGIN attributes\n  NAME inflow\n  METHOD %s\nEND attributes\nBEGIN timeseries\n" % ts_method.upper()
          + "".join(f"  {t:.6f} {v:.8g}\n" for t, v in ts) + "END timeseries\n")
    write(f"{ws}/chf.flw", "BEGIN options\n  TS6 FILEIN chf.flw.ts\nEND options\nBEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  1 inflow\nEND period 1\n")
    rough = P["n"]
    if zdg_compensate:
        rough = P["n"] / ((lconv if lconv else 1.0) ** (1.0 / 3.0) * (tconv if tconv else 1.0))
    write(f"{ws}/chf.zdg", f"BEGIN options\nEND options\nBEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  {nr} 1 {W * fL:.6f} {P['bed_slope']} {rough:.10g}\nEND period 1\n")
    write(f"{ws}/chf.oc", "BEGIN options\n  BUDGET FILEOUT chf.bud\n  STAGE FILEOUT chf.stage\nEND options\nBEGIN period 1\n  SAVE STAGE ALL\n  SAVE BUDGET ALL\n  PRINT BUDGET LAST\nEND period 1\n")
    # exchange
    bedleak = P["kbed"] / P["bthick"] / fT * bedleak_factor           # 1/T
    exg = "BEGIN options\n  PRINT_FLOWS\nEND options\n"
    exg += f"BEGIN dimensions\n  NEXG {nr}\nEND dimensions\nBEGIN exchangedata\n"
    for i, r in enumerate(reaches):
        ri, cj = r["cellid"]
        cf = r["length"] * fL
        if cfact_area:
            cf = r["length"] * W * fL * fL
        exg += f"  {i+1}  1 {ri+1} {cj+1}  {bedleak:.10g}  {cf:.6f}\n"
    exg += "END exchangedata\n"
    write(f"{ws}/chf.exg", exg)
    meta = dict(fL=fL, fT=fT, spt=spt, nr=nr, bots=bots, t0=1.0 if steady_ic else 0.0,
                reaches=[(r["smid"], r["cellid"], r["length"]) for r in reaches])
    return meta


def run(ws):
    r = subprocess.run([NIGHTLY], cwd=ws, capture_output=True, text=True)
    if "Normal termination" not in r.stdout:
        raise RuntimeError(f"MF6 failed in {ws}:\n" + r.stdout[-1500:])


def results(ws, meta):
    fL, fT, spt = meta["fL"], meta["fT"], meta["spt"]
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "chf.bud"), precision="double")
    times = np.array(cbc.get_times())
    zdg = np.array([-float(rec["q"].sum()) for rec in cbc.get_data(text="ZDG")])     # outflow, model L3/T
    qcfs = zdg / (fL ** 3 * spt)
    st = flopy.utils.HeadFile(os.path.join(ws, "chf.stage"), text="STAGE", precision="double")
    stages = st.get_alldata()[:, 0, 0, :] / fL if st.get_alldata().ndim == 4 else st.get_alldata().reshape(len(times), -1) / fL
    # net exchange into the creek from the CHF water balance (all CHF budget terms + exchange = 0)
    flw = np.array([float(rec["q"].sum()) for rec in cbc.get_data(text="FLW")])
    sto = np.array([float(np.sum(rec["q"])) if getattr(rec, "dtype", None) is not None and rec.dtype.names else float(np.sum(rec))
                    for rec in cbc.get_data(text="STORAGE")])
    if sto.size < flw.size:
        sto = np.concatenate([np.zeros(flw.size - sto.size), sto])
    gain = (zdg - flw - sto) / (fL ** 3 * spt)
    return dict(times_d=times / fT, qout_cfs=qcfs, stages_ft=stages, gain_cfs=gain)


def gauge_reach(meta, xy, cell=500.0, nrow=20):
    i = int((nrow * cell - xy[1]) // cell); j = int(xy[0] // cell)
    for k, (smid, cid, L) in enumerate(meta["reaches"]):
        if cid == (i, j):
            return k
    raise ValueError("gauge not on creek")


GAUGE_A = (11260.0, 4266.0)   # gauge on the creek (local ft), mid-valley


def compute_answer(rootws, **kw):
    refine = kw.get("refine", 1)
    mb = build(os.path.join(rootws, "base"), pump=False, **kw); run(os.path.join(rootws, "base"))
    mp = build(os.path.join(rootws, "pump"), pump=True, **kw); run(os.path.join(rootws, "pump"))
    rb = results(os.path.join(rootws, "base"), mb); rp = results(os.path.join(rootws, "pump"), mp)
    t0 = mp["t0"]
    t = rp["times_d"]; tr = t > t0 + 1e-9                      # transient steps (day 1..120 of pumping)
    dt = np.diff(np.concatenate([[t0], t[tr]]))
    dep = rb["qout_cfs"][tr] - rp["qout_cfs"][tr]
    dep_vol = float(np.sum(dep * dt) * 86400.0 / FT3_PER_ACFT)
    kA = gauge_reach(mp, GAUGE_A, cell=P["cell"] / refine, nrow=P["nrow"] * refine)
    bots = np.array(mp["bots"])
    depth_A = float(rp["stages_ft"][-1, kA] - bots[kA])
    depth_out = float(rp["stages_ft"][-1, -1] - bots[-1])
    ans = dict(depletion_day120_cfs=float(dep[-1]), depletion_volume_acft=dep_vol,
               depth_gauge_ft=depth_A, depth_outlet_ft=depth_out, creek_gain_day120_cfs=float(rp["gain_cfs"][-1]))
    extra = dict(qout_base_day120=float(rb["qout_cfs"][-1]), qout_pump_day120=float(rp["qout_cfs"][-1]),
                 gauge_reach=int(kA + 1), nreach=mp["nr"], gain_base_day120=float(rb["gain_cfs"][-1]),
                 pump_cfs=P["well_gpm"] * GPM_TO_CFS)
    return ans, extra


if __name__ == "__main__":
    root = os.path.join(HERE, "run")
    ans, extra = compute_answer(root)
    print(json.dumps(ans, indent=1)); print(extra)
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(ans, f, indent=1)
