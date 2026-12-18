"""XSA05 reference: design-storm sheet flow and infiltration on a sloping pasture (OLF-GWF, MF6 develop build).

Reference built in SI units (m, s), so no Manning/gravity conversion factors are needed (the ft-s variant with
compensation is checked in verify.py).  Trap variants are switched by keyword options.
"""
import json, os, shutil, subprocess
import numpy as np
import pandas as pd
import flopy

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA05"))
NIGHTLY = "/opt/agentflopy/envs/mf6-develop/mf6"
FT = 0.3048
G_SI = 9.80665     # value hard-wired in MF6 CDB (DGRAVITY)

P = dict(n=0.15, ks_in_hr=0.25, crust_ft=0.5, kaq_ft_d=4.0, sy=0.10, ss=1e-5, aq_thick_ft=15.0, wt_depth_ft=3.0,
         t_end_min=360.0, outlet_cell=(20, 15))


def read_dem():
    with open(os.path.join(INP, "pasture_dem.asc")) as f:
        hdr = {}
        for _ in range(6):
            k, v = f.readline().split(); hdr[k.lower()] = float(v)
        z = np.loadtxt(f)
    return hdr, z


def read_storm(fix=True, shift_min=0.0):
    df = pd.read_csv(os.path.join(INP, "design_storm_5min.csv"))
    d = df["depth_in"].values.astype(float).copy()
    if fix:
        bad = d > 2.0                      # 6.91 at 65 min is millimetres (makes the total 2.43 in)
        d[bad] = d[bad] / 25.4
    t_end = df["interval_end_min"].values.astype(float)
    t_start = t_end - 5.0 + shift_min
    return t_start, d


def write(p, t):
    with open(p, "w") as f:
        f.write(t)


def dem_function(x, y):
    """Analytic surface used to generate pasture_dem.asc (for grid-refinement checks only)."""
    return 812.0 + 0.025 * y + 0.015 * np.abs(x - 300.0) + 0.15 * np.sin(x / 47.0) * np.cos(y / 61.0)


def build(ws, units=("m", "seconds"), dt_s=30.0, fix_storm=True, storm_shift_min=0.0, cdb_compensate=True,
          lconv_override=None, cfact_mode="area", no_sto=False, exg_layer=1, nlay=1, refine=1, bedleak_factor=1.0):
    lunit, tunit = units
    fL = FT if lunit == "m" else 1.0                  # ft -> model length
    spt = {"seconds": 1.0, "minutes": 60.0}[tunit]    # seconds per model time unit
    if os.path.exists(ws):
        shutil.rmtree(ws)
    os.makedirs(ws)
    hdr, z = read_dem()
    nrow0, ncol0 = z.shape
    cs = hdr["cellsize"] / refine
    if refine > 1:   # refined grid: evaluate the analytic surface at the refined cell centres
        nr_, nc_ = nrow0 * refine, ncol0 * refine
        xc = (np.arange(nc_) + 0.5) * cs; yc = (nr_ - np.arange(nr_) - 0.5) * cs
        X, Y = np.meshgrid(xc, yc)
        zr = np.round(dem_function(X, Y), 2)
    else:
        zr = z
    nrow, ncol = zr.shape
    nstp = int(round(P["t_end_min"] * 60.0 / dt_s))
    # ---------------- GWF ----------------
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=ws, exe_name=NIGHTLY)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(P["t_end_min"] * 60.0 / spt, nstp, 1.0)], time_units=tunit)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    top = zr * fL
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=cs * fL, delc=cs * fL, top=top,
                            botm=[(zr - P["aq_thick_ft"]) * fL])
    kfac = fL / (86400.0 / spt)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=P["kaq_ft_d"] * kfac)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=P["sy"], ss=P["ss"] / fL, transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=(zr - P["wt_depth_ft"]) * fL)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowIms(sim, filename="sim.ims", print_option="SUMMARY", complexity="complex",
                         outer_dvclose=1e-5 * fL / FT, outer_maximum=600, under_relaxation="dbd",
                         inner_maximum=300, inner_dvclose=1e-8 * fL / FT, rcloserecord=[1e-6 * (fL / FT) ** 3 / spt, ""],
                         linear_acceleration="bicgstab", backtracking_number=0)
    sim.write_simulation(silent=True)
    # ---------------- OLF ----------------
    write(f"{ws}/mfsim.nam", """BEGIN options
END options
BEGIN timing
  TDIS6  sim.tdis
END timing
BEGIN models
  GWF6  gwf.nam  gwf
  OLF6  olf.nam  olf
END models
BEGIN exchanges
  OLF6-GWF6  olf.exg  olf  gwf
END exchanges
BEGIN solutiongroup 1
  IMS6  sim.ims  gwf olf
END solutiongroup
""")
    pk = ["DIS2D6  olf.dis2d  dis", "DFW6  olf.dfw  dfw", "IC6  olf.ic  ic", "PCP6  olf.pcp  pcp", "CDB6  olf.cdb  cdb", "OC6  olf.oc  oc"]
    if not no_sto:
        pk.append("STO6  olf.sto  sto")
    write(f"{ws}/olf.nam", "BEGIN options\n  SAVE_FLOWS\nEND options\nBEGIN packages\n" + "".join(f"  {p}\n" for p in pk) + "END packages\n")
    s = f"BEGIN options\n  LENGTH_UNITS {'meters' if lunit == 'm' else 'feet'}\nEND options\nBEGIN dimensions\n  NROW {nrow}\n  NCOL {ncol}\nEND dimensions\n"
    s += f"BEGIN griddata\n  DELR\n    CONSTANT {cs * fL}\n  DELC\n    CONSTANT {cs * fL}\n  BOTTOM\n    INTERNAL\n"
    s += "".join("      " + " ".join(f"{v * fL:.6f}" for v in row) + "\n" for row in zr) + "END griddata\n"
    write(f"{ws}/olf.dis2d", s)
    lconv = 1.0 if lunit == "m" else 3.28081
    if lconv_override is not None:
        lconv = lconv_override
    tconv = spt
    opts = ""
    if lconv not in (None, False, 1.0): opts += f"  LENGTH_CONVERSION {lconv}\n"
    if tconv != 1.0: opts += f"  TIME_CONVERSION {tconv}\n"
    write(f"{ws}/olf.dfw", f"BEGIN options\n{opts}END options\nBEGIN griddata\n  MANNINGSN\n    CONSTANT {P['n']}\nEND griddata\n")
    write(f"{ws}/olf.ic", "BEGIN griddata\n  STRT\n    INTERNAL\n" + "".join("      " + " ".join(f"{v * fL:.6f}" for v in row) + "\n" for row in zr) + "END griddata\n")
    if not no_sto:
        write(f"{ws}/olf.sto", "BEGIN options\nEND options\nBEGIN period 1\n  TRANSIENT\nEND period 1\n")
    ts0, dep = read_storm(fix=fix_storm, shift_min=storm_shift_min)
    rate = dep / 12.0 * fL / (5.0 * 60.0) * spt            # in per 5 min -> model L/T
    tsl = [(t0 * 60.0 / spt, r) for t0, r in zip(ts0, rate)]
    tsl = ([(0.0, 0.0)] if tsl[0][0] > 0 else []) + tsl + [((ts0[-1] + 5.0) * 60.0 / spt, 0.0), (P["t_end_min"] * 60.0 / spt + 1.0, 0.0)]
    write(f"{ws}/olf.pcp.ts", "BEGIN attributes\n  NAME rain\n  METHOD STEPWISE\nEND attributes\nBEGIN timeseries\n" + "".join(f"  {t:.6f} {v:.10g}\n" for t, v in tsl) + "END timeseries\n")
    rows = "".join(f"  {i+1} {j+1} rain\n" for i in range(nrow) for j in range(ncol))
    write(f"{ws}/olf.pcp", f"BEGIN options\n  TS6 FILEIN olf.pcp.ts\nEND options\nBEGIN dimensions\n  MAXBOUND {nrow*ncol}\nEND dimensions\nBEGIN period 1\n{rows}END period 1\n")
    wcdb = cs * fL
    if cdb_compensate and lunit == "ft":
        wcdb = cs * fL * np.sqrt(32.174 / G_SI)     # MF6 CDB uses g = 9.80665 whatever the units
    rows = "".join(f"  {nrow} {j+1} 0 {wcdb:.8f}\n" for j in range(ncol))
    write(f"{ws}/olf.cdb", f"BEGIN options\nEND options\nBEGIN dimensions\n  MAXBOUND {ncol}\nEND dimensions\nBEGIN period 1\n{rows}END period 1\n")
    write(f"{ws}/olf.oc", "BEGIN options\n  BUDGET FILEOUT olf.bud\n  STAGE FILEOUT olf.stage\nEND options\nBEGIN period 1\n  SAVE STAGE ALL\n  SAVE BUDGET ALL\nEND period 1\n")
    bedleak = P["ks_in_hr"] / 12.0 / 3600.0 * spt / P["crust_ft"] * bedleak_factor   # 1/T
    cf = {"area": (cs * fL) ** 2, "length": cs * fL}[cfact_mode]
    exg = f"BEGIN options\nEND options\nBEGIN dimensions\n  NEXG {nrow*ncol}\nEND dimensions\nBEGIN exchangedata\n"
    exg += "".join(f"  {i+1} {j+1}  {exg_layer} {i+1} {j+1}  {bedleak:.10g}  {cf:.8g}\n" for i in range(nrow) for j in range(ncol))
    write(f"{ws}/olf.exg", exg + "END exchangedata\n")
    return dict(fL=fL, spt=spt, nrow=nrow, ncol=ncol, cs=cs, z=zr, refine=refine)


def run(ws):
    r = subprocess.run([NIGHTLY], cwd=ws, capture_output=True, text=True)
    if "Normal termination" not in r.stdout:
        raise RuntimeError(f"MF6 failed in {ws}:\n" + r.stdout[-1200:])


def results(ws, meta):
    fL, spt = meta["fL"], meta["spt"]
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "olf.bud"), precision="double")
    t = np.array(cbc.get_times()) * spt / 60.0                    # minutes
    q = np.array([-float(r["q"].sum()) for r in cbc.get_data(text="CDB")]) / fL ** 3 / spt   # ft3/s out
    pcp = np.array([float(r["q"].sum()) for r in cbc.get_data(text="PCP")]) / fL ** 3 / spt
    sto = cbc.get_data(text="STORAGE")
    stov = np.array([float(np.sum(r["q"])) if getattr(r, "dtype", None) is not None and r.dtype.names else float(np.sum(r)) for r in sto]) / fL ** 3 / spt
    infil = pcp - q + stov            # OLF balance: rain - outflow + storage release - infiltration = 0
    dt = np.diff(np.concatenate([[0.0], t])) * 60.0
    area = meta["nrow"] * meta["ncol"] * meta["cs"] ** 2
    st = flopy.utils.HeadFile(os.path.join(ws, "olf.stage"), text="STAGE", precision="double").get_alldata()
    st = st.reshape(st.shape[0], meta["nrow"], meta["ncol"]) / fL
    r0, c0 = P["outlet_cell"]
    rf = meta["refine"]
    rows = slice((r0 - 1) * rf, r0 * rf); cols = slice((c0 - 1) * rf, c0 * rf)
    depth_out = (st[:, rows, cols] - meta["z"][rows, cols][None]).reshape(st.shape[0], -1)
    if rf > 1:   # use the last (southernmost) row of sub-cells, averaged across the sub-columns
        depth_out = (st[:, (r0 * rf - 1), cols] - meta["z"][r0 * rf - 1, cols][None]).mean(axis=1)
    else:
        depth_out = depth_out[:, 0]
    k = int(np.argmax(q))
    return dict(t_min=t, q_cfs=q, rain_cfs=pcp, infil_cfs=infil, area=area,
                ans=dict(peak_outflow_cfs=float(q[k]), time_of_peak_min=float(t[k]),
                         runoff_depth_in=float(np.sum(q * dt) / area * 12.0),
                         infiltration_depth_in=float(np.sum(infil * dt) / area * 12.0),
                         max_depth_outlet_in=float(depth_out.max() * 12.0)),
                rain_depth_in=float(np.sum(pcp * dt) / area * 12.0))


def compute_answer(ws, **kw):
    meta = build(ws, **kw)
    run(ws)
    return results(ws, meta)


if __name__ == "__main__":
    import time
    t0 = time.time()
    r = compute_answer(os.path.join(HERE, "run"))
    print(json.dumps(r["ans"], indent=1), "rain_in", r["rain_depth_in"], "elapsed", time.time() - t0)
    with open(os.path.join(HERE, "answer.json"), "w") as f:
        json.dump(r["ans"], f, indent=1)
