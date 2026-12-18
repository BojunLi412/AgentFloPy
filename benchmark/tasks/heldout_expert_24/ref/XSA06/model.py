"""XSA06 reference: automatic head-gate control of an unlined irrigation canal (CHF) seeping into a shallow
aquifer (GWF), run through the MF6 API with the develop-build libmf6 (raw xmipy; modflowapi cannot load CHF).
Reference built in SI units (m, s).  Trap variants are switched by keywords."""
import json, os, shutil
import numpy as np
import pandas as pd
import flopy
from xmipy import XmiWrapper

HERE = os.path.dirname(os.path.abspath(__file__))
INP = os.path.normpath(os.path.join(HERE, "..", "..", "inputs", "XSA06"))
NIGHTLY_DIR = "/opt/agentflopy/envs/mf6-develop"
LIB = NIGHTLY_DIR + "/libmf6.so"
FT = 0.3048
G_SI = 9.80665
P = dict(nrow=15, ncol=40, cell=400.0, top=110.0, bot=40.0, k=40.0, sy=0.15, ss=1e-5,
         z0=100.0, slope=0.0002, n=0.025, xs_b=8.0, xs_z=1.5, xs_h=5.0, kbed=0.5, bthick=1.0,
         wt_below_bed=2.0, ghb_cond=400.0, depth0=3.0, q0=30.0, qtarget=30.0, gain=0.6, qmax=60.0, hours=72)


def write(p, t):
    with open(p, "w") as f:
        f.write(t)


def build(ws, units=("m", "seconds"), cdb_compensate=True, lconv_override=None, cfact_mode="length",
          ic_mode="stage", steps_per_hour=1, bedleak_factor=1.0, refine=1, section="trapezoid", tail_bc="cdb"):
    lunit, tunit = units
    fL = FT if lunit == "m" else 1.0
    spt = {"seconds": 1.0, "minutes": 60.0, "hours": 3600.0}[tunit]
    fT = 86400.0 / spt                      # model time units per day
    if os.path.exists(ws):
        shutil.rmtree(ws)
    nr, nc, cs = P["nrow"] * refine, P["ncol"] * refine, P["cell"] / refine
    W = P["xs_b"] + 2 * P["xs_z"] * P["xs_h"]
    sim = flopy.mf6.MFSimulation(sim_name="canal", sim_ws=ws, exe_name=NIGHTLY_DIR + "/mf6")
    nstp = P["hours"] * steps_per_hour
    flopy.mf6.ModflowTdis(sim, nper=1, time_units=tunit, perioddata=[(P["hours"] * 3600.0 / spt, nstp, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nr, ncol=nc, delr=cs * fL, delc=cs * fL, top=P["top"] * fL, botm=P["bot"] * fL)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=P["k"] * fL / fT)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, sy=P["sy"], ss=P["ss"] / fL, transient={0: True})
    xc = (np.arange(nc) + 0.5) * cs
    h0 = P["z0"] - P["slope"] * xc - P["wt_below_bed"]
    flopy.mf6.ModflowGwfic(gwf, strt=np.tile(h0 * fL, (nr, 1)))
    ghb = [[(0, i, j), h0[j] * fL, P["ghb_cond"] / refine * fL ** 2 / fT] for i in (0, nr - 1) for j in range(nc)]
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data={0: ghb})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowIms(sim, filename="sim.ims", print_option="SUMMARY", complexity="complex",
                         outer_dvclose=1e-5 * fL, outer_maximum=300, under_relaxation="dbd",
                         inner_maximum=300, inner_dvclose=1e-7 * fL, rcloserecord=[1e-3 * fL ** 3 / spt, "strict"],
                         linear_acceleration="bicgstab", backtracking_number=0)
    sim.write_simulation(silent=True)
    write(f"{ws}/mfsim.nam", """BEGIN options
END options
BEGIN timing
  TDIS6  canal.tdis
END timing
BEGIN models
  GWF6  gwf.nam  gwf
  CHF6  chf.nam  canal
END models
BEGIN exchanges
  CHF6-GWF6  chf.exg  canal  gwf
END exchanges
BEGIN solutiongroup 1
  IMS6  sim.ims  gwf canal
END solutiongroup
""")
    write(f"{ws}/chf.nam", "BEGIN options\n  SAVE_FLOWS\nEND options\nBEGIN packages\n  DISV1D6 chf.disv1d disv1d\n  DFW6 chf.dfw dfw\n  CXS6 chf.cxs cxs\n  IC6 chf.ic ic\n  STO6 chf.sto sto\n  FLW6 chf.flw headgate\n  CDB6 chf.cdb tail\n  OC6 chf.oc oc\nEND packages\n")
    row = nr // 2                     # canal along the centre row (row 8 of 15)
    yc = (nr - row - 0.5) * cs
    bots = P["z0"] - P["slope"] * xc
    s = f"BEGIN options\n  LENGTH_UNITS {'meters' if lunit == 'm' else 'feet'}\nEND options\nBEGIN dimensions\n  NODES {nc}\n  NVERT {nc + 1}\nEND dimensions\n"
    s += f"BEGIN griddata\n  WIDTH\n    CONSTANT {W * fL:.8f}\n  BOTTOM\n    INTERNAL\n" + "".join(f"      {b * fL:.8f}\n" for b in bots) + "END griddata\n"
    s += "BEGIN vertices\n" + "".join(f"  {i+1} {i * cs * fL:.6f} {yc * fL:.6f}\n" for i in range(nc + 1)) + "END vertices\n"
    s += "BEGIN cell1d\n" + "".join(f"  {i+1} 0.5 2 {i+1} {i+2}\n" for i in range(nc)) + "END cell1d\n"
    write(f"{ws}/chf.disv1d", s)
    lconv = 1.0 if lunit == "m" else 3.28081
    if lconv_override is not None:
        lconv = lconv_override
    o = ""
    if lconv not in (False, None, 1.0): o += f"  LENGTH_CONVERSION {lconv}\n"
    if spt != 1.0: o += f"  TIME_CONVERSION {spt}\n"
    idc = 1 if section == "trapezoid" else 0
    if section == "rect_bottom":
        W = P["xs_b"]
    write(f"{ws}/chf.dfw", f"BEGIN options\n{o}END options\nBEGIN griddata\n  MANNINGSN\n    CONSTANT {P['n']}\n  IDCXS\n    CONSTANT {idc}\nEND griddata\n")
    if section != "trapezoid":   # trap: hydraulically wide rectangular channel, WIDTH re-written below
        t = open(f"{ws}/chf.disv1d").read()
        import re as _re
        t = _re.sub(r"WIDTH\n    CONSTANT [0-9.eE+-]+", f"WIDTH\n    CONSTANT {W * fL:.8f}", t)
        write(f"{ws}/chf.disv1d", t)
    x1 = P["xs_z"] * P["xs_h"] / W
    write(f"{ws}/chf.cxs", f"BEGIN dimensions\n  NSECTIONS 1\n  NPOINTS 4\nEND dimensions\nBEGIN packagedata\n  1 4\nEND packagedata\nBEGIN crosssectiondata\n"
          f"  1 0.0 {P['xs_h'] * fL:.8f} 1.0\n  1 {x1:.10f} 0.0 1.0\n  1 {1 - x1:.10f} 0.0 1.0\n  1 1.0 {P['xs_h'] * fL:.8f} 1.0\nEND crosssectiondata\n")
    strt = bots + P["depth0"] if ic_mode == "stage" else np.full(nc, P["depth0"])
    write(f"{ws}/chf.ic", "BEGIN griddata\n  STRT\n    INTERNAL\n" + "".join(f"      {v * fL:.8f}\n" for v in strt) + "END griddata\n")
    write(f"{ws}/chf.sto", "BEGIN period 1\n  TRANSIENT\nEND period 1\n")
    q0 = P["q0"] * (FT ** 3 if lunit == "m" else 1.0) * spt
    write(f"{ws}/chf.flw", f"BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  1 {q0:.10g}\nEND period 1\n")
    wcdb = W * fL
    if cdb_compensate and lunit == "ft":
        wcdb = W * np.sqrt(32.174 / G_SI)
    if cdb_compensate and lunit == "ft" and spt != 1.0:
        raise ValueError("compensation implemented for seconds only")
    if tail_bc == "cdb":
        write(f"{ws}/chf.cdb", f"BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  {nc} {idc} {wcdb:.10g}\nEND period 1\n")
    else:   # trap: normal-depth (ZDG) tail instead of the free overfall
        t = open(f"{ws}/chf.nam").read().replace("CDB6 chf.cdb tail", "ZDG6 chf.zdg tail"); write(f"{ws}/chf.nam", t)
        write(f"{ws}/chf.zdg", f"BEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  {nc} {idc} {W * fL:.10g} {P['slope']} {P['n']}\nEND period 1\n")
    write(f"{ws}/chf.oc", "BEGIN options\n  BUDGET FILEOUT chf.bud\n  STAGE FILEOUT chf.stage\nEND options\nBEGIN period 1\n  SAVE STAGE ALL\n  SAVE BUDGET ALL\nEND period 1\n")
    bedleak = P["kbed"] / P["bthick"] / fT * bedleak_factor
    cf = {"length": cs * fL, "area": cs * W * fL ** 2}[cfact_mode]
    write(f"{ws}/chf.exg", "BEGIN options\nEND options\n" + f"BEGIN dimensions\n  NEXG {nc}\nEND dimensions\nBEGIN exchangedata\n"
          + "".join(f"  {j+1}  1 {row+1} {j+1}  {bedleak:.10g}  {cf:.8g}\n" for j in range(nc)) + "END exchangedata\n")
    return dict(fL=fL, spt=spt, bots=bots, row=row, nc=nc, steps_per_hour=steps_per_hour, refine=refine, cs=cs)


def run_control(ws, meta, var="Q", tail_sign=1.0):
    fL, spt = meta["fL"], meta["spt"]
    q3 = (FT ** 3 if fL != 1.0 else 1.0) * spt            # cfs -> model L3/T
    cwd = os.getcwd(); os.chdir(ws)
    mf6 = XmiWrapper(LIB, working_directory=".")
    mf6.initialize()
    a_flw = mf6.get_var_address(var, "CANAL", "HEADGATE")
    a_cdb = mf6.get_var_address("SIMVALS", "CANAL", "TAIL")
    sph = meta["steps_per_hour"]
    qin = P["q0"]; qtail = None; k = 0; log = []
    while mf6.get_current_time() < mf6.get_end_time():
        mf6.prepare_time_step(mf6.get_time_step())
        mf6.prepare_solve(1)
        hour = k // sph + 1
        if k % sph == 0 and hour >= 2:
            qin = float(np.clip(qin + P["gain"] * (P["qtarget"] - qtail), 0.0, P["qmax"]))
            mf6.get_value_ptr(a_flw).ravel()[0] = qin * q3
        for it in range(400):
            if mf6.solve(1):
                break
        else:
            raise RuntimeError("no convergence at step %d" % k)
        mf6.finalize_solve(1)
        if k % sph == sph - 1:
            qtail = tail_sign * (-float(mf6.get_value_ptr(a_cdb)[0])) / q3
            log.append(dict(hour=hour, qin=qin, qtail=-float(mf6.get_value_ptr(a_cdb)[0]) / q3))
        mf6.finalize_time_step()
        k += 1
    mf6.finalize(); os.chdir(cwd)
    return log


def results(ws, meta, log):
    fL, spt = meta["fL"], meta["spt"]
    q3 = (FT ** 3 if fL != 1.0 else 1.0) * spt
    cbc = flopy.utils.CellBudgetFile(os.path.join(ws, "chf.bud"), precision="double")
    times = np.array(cbc.get_times()) * spt                 # seconds
    dt = np.diff(np.concatenate([[0.0], times]))
    flw = np.array([float(r["q"].sum()) for r in cbc.get_data(text="FLW")]) / q3      # cfs
    cdb = np.array([-float(r["q"].sum()) for r in cbc.get_data(text="CDB" if b"CDB" in b"".join(cbc.get_unique_record_names()) else "ZDG")]) / q3
    sto = np.array([float(np.sum(r["q"])) if getattr(r, "dtype", None) is not None and r.dtype.names else float(np.sum(r))
                    for r in cbc.get_data(text="STORAGE")]) / q3
    seep = flw - cdb + sto                                   # CHF balance: in - out + storage release - seepage = 0
    st = flopy.utils.HeadFile(os.path.join(ws, "chf.stage"), text="STAGE", precision="double").get_alldata()
    st = st.reshape(st.shape[0], -1) / fL
    depth_tail = float(st[-1, -1] - meta["bots"][-1])
    jm = int(8200.0 // meta["cs"])                         # canal reach containing the check gauge at x = 8,200 ft
    depth_mid = float(st[-1, jm] - meta["bots"][jm])
    return dict(headgate_volume_acft=float(np.sum(flw * dt) / 43560.0),
                seepage_volume_acft=float(np.sum(seep * dt) / 43560.0),
                headgate_q_hour72_cfs=float(flw[-1]),
                gauge_depth_hour72_ft=depth_mid, tail_depth_hour72_ft=depth_tail)


def compute_answer(ws, build_kw=None, run_kw=None):
    meta = build(ws, **(build_kw or {}))
    log = run_control(ws, meta, **(run_kw or {}))
    return results(ws, meta, log), log


if __name__ == "__main__":
    ans, log = compute_answer(os.path.join(HERE, "run"))
    print(json.dumps(ans, indent=1))
    for e in log[::6] + [log[-1]]:
        print(e["hour"], round(e["qin"], 3), round(e["qtail"], 3))
    json.dump(ans, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
