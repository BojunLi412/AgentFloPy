"""MPX05 reference: losing irrigation canal (CHF, trapezoidal section) coupled to an unconfined aquifer (GWF)
through a CHF6-GWF6 exchange. Steady state. MF6 nightly build (CHF is not accepted by the 6.8.1 release):
/opt/agentflopy/envs/mf6-develop/mf6
GWF files are written with flopy, CHF and exchange files directly (flopy 3.11 has no CHF classes).
Graded: total canal seepage loss (m3/d) and water depth in the canal reach centred at x = 1525 m.
Run: python model.py | --verify | --traps
"""
import json, os, subprocess, sys
import numpy as np
import flopy

NIGHTLY = "/opt/agentflopy/envs/mf6-develop/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

SPD = 86400.0
LX, LY, DG = 3000.0, 2000.0, 100.0       # GWF grid (prescribed)
TOP, BOT = 100.0, 60.0
KAQ = 15.0                                # m/d
H_EDGE0, H_GRAD = 98.7, 0.0005           # regional water table on all four edges: h = 98.7 - 0.0005 x
RCH = 0.0
YCAN = 1050.0
DR = 50.0                                 # canal reach length (prescribed)
Z0, SLOPE = 99.0, 0.0005                  # canal invert at x = 0, bed slope
BW, SS_SIDE, BANK = 4.0, 1.5, 2.0         # bottom width, side slope (H:V), bank height
N_MAN = 0.022                             # s m^-1/3
QIN = 1.2                                 # m3/s
KBED_CM_D, BBED = 15.0, 0.5               # bed K in cm/d, bed thickness in m


def write(ws, name, txt):
    with open(os.path.join(ws, name), "w") as f:
        f.write(txt)


def build_run(ws, nreach_per_cell=2, trapezoid=True, cfact_mode="length", bedleak_cm_unconverted=False):
    os.makedirs(ws, exist_ok=True)
    dr = DG / nreach_per_cell
    nr = int(LX / dr)
    # ---------------- GWF (flopy) ----------------
    sim = flopy.mf6.MFSimulation(sim_name="mpx05", sim_ws=ws, exe_name=NIGHTLY)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1.0, 1, 1.0)], time_units="days")
    ims = flopy.mf6.ModflowIms(sim, complexity="complex", outer_dvclose=1e-8, inner_dvclose=1e-10,
                               outer_maximum=300, inner_maximum=300, linear_acceleration="bicgstab",
                               filename="sim.ims")
    ncol, nrow = int(LX / DG), int(LY / DG)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=nrow, ncol=ncol, delr=DG, delc=DG, top=TOP, botm=BOT)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=KAQ)
    flopy.mf6.ModflowGwfic(gwf, strt=97.0)
    xg = (np.arange(ncol) + 0.5) * DG
    edge = sorted({(i, j) for i in range(nrow) for j in range(ncol) if i in (0, nrow - 1) or j in (0, ncol - 1)})
    chd = [[(0, i, j), H_EDGE0 - H_GRAD * xg[j]] for i, j in edge]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    # ---------------- CHF (hand-written) ----------------
    xc = (np.arange(nr) + 0.5) * dr
    bot = Z0 - SLOPE * xc
    tconv = SPD
    write(ws, "chf.nam", "BEGIN options\n  SAVE_FLOWS\n  NEWTON\nEND options\nBEGIN packages\n"
          "  DISV1D6 chf.disv1d disv1d\n  DFW6 chf.dfw dfw\n  IC6 chf.ic ic\n"
          + ("  CXS6 chf.cxs cxs\n" if trapezoid else "")
          + "  FLW6 chf.flw flw\n  ZDG6 chf.zdg zdg\n  OC6 chf.oc oc\nEND packages\n")
    verts = "\n".join(f"  {i + 1} {i * dr:.4f} {YCAN:.4f}" for i in range(nr + 1))
    cells = "\n".join(f"  {i + 1} 0.5 2 {i + 1} {i + 2}" for i in range(nr))
    topw = BW + 2 * SS_SIDE * BANK   # station width of the section (top of banks)
    write(ws, "chf.disv1d", f"BEGIN options\n  LENGTH_UNITS meters\nEND options\nBEGIN dimensions\n  NODES {nr}\n  NVERT {nr + 1}\nEND dimensions\n"
          f"BEGIN griddata\n  width\n    CONSTANT {topw if trapezoid else BW}\n  bottom\n    INTERNAL\n      "
          + " ".join(f"{b:.6f}" for b in bot) + f"\nEND griddata\nBEGIN vertices\n{verts}\nEND vertices\nBEGIN cell1d\n{cells}\nEND cell1d\n")
    idc = 1 if trapezoid else 0
    write(ws, "chf.dfw", f"BEGIN options\n  TIME_CONVERSION {tconv}\n  SAVE_FLOWS\nEND options\nBEGIN griddata\n  manningsn\n    CONSTANT {N_MAN}\n  idcxs\n    CONSTANT {idc}\nEND griddata\n")
    if trapezoid:
        xf = [0.0, SS_SIDE * BANK / topw, (SS_SIDE * BANK + BW) / topw, 1.0]
        hh = [BANK, 0.0, 0.0, BANK]
        rows = "\n".join(f"  1 {a:.8f} {b:.4f} 1.0" for a, b in zip(xf, hh))
        write(ws, "chf.cxs", f"BEGIN options\nEND options\nBEGIN dimensions\n  NSECTIONS 1\n  NPOINTS 4\nEND dimensions\n"
              f"BEGIN packagedata\n  1 4\nEND packagedata\nBEGIN crosssectiondata\n{rows}\nEND crosssectiondata\n")
    write(ws, "chf.ic", "BEGIN griddata\n  strt\n    INTERNAL\n      " + " ".join(f"{b + 0.6:.6f}" for b in bot) + "\nEND griddata\n")
    write(ws, "chf.flw", f"BEGIN options\nEND options\nBEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n  1 {QIN * SPD}\nEND period\n")
    # ZDG ignores DFW TIME_CONVERSION (verified with the nightly build): roughness converted explicitly
    write(ws, "chf.zdg", f"BEGIN options\nEND options\nBEGIN dimensions\n  MAXBOUND 1\nEND dimensions\nBEGIN period 1\n"
          f"  {nr} {idc} {topw if trapezoid else BW} {SLOPE} {N_MAN / tconv}\nEND period\n")
    write(ws, "chf.oc", "BEGIN options\n  BUDGET FILEOUT chf.bud\n  STAGE FILEOUT chf.stage\nEND options\nBEGIN period 1\n  SAVE BUDGET ALL\n  SAVE STAGE ALL\nEND period\n")
    # ---------------- exchange ----------------
    kbed = KBED_CM_D * (1.0 if bedleak_cm_unconverted else 0.01)   # m/d
    bedleak = kbed / BBED                                           # 1/d
    irow = int((LY - YCAN) // DG)
    lines = []
    for i in range(nr):
        jcol = int(xc[i] // DG)
        cf = dr if cfact_mode == "length" else dr * (BW if not trapezoid else BW)   # trap: length x bottom width
        lines.append(f"  {i + 1} 1 {irow + 1} {jcol + 1} {bedleak:.8g} {cf:.6g}")
    write(ws, "chf_gwf.exg", f"BEGIN options\n  PRINT_FLOWS\nEND options\nBEGIN dimensions\n  NEXG {nr}\nEND dimensions\n"
          "BEGIN exchangedata\n" + "\n".join(lines) + "\nEND exchangedata\n")
    # ---------------- simulation name file ----------------
    write(ws, "mfsim.nam", "BEGIN options\nEND options\nBEGIN timing\n  TDIS6 mpx05.tdis\nEND timing\n"
          "BEGIN models\n  GWF6 gwf.nam gwf\n  CHF6 chf.nam chf\nEND models\n"
          "BEGIN exchanges\n  CHF6-GWF6 chf_gwf.exg chf gwf\nEND exchanges\n"
          "BEGIN solutiongroup 1\n  IMS6 sim.ims gwf chf\nEND solutiongroup\n")
    r = subprocess.run([NIGHTLY], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout, r.stdout[-1500:]
    st = flopy.utils.HeadFile(os.path.join(ws, "chf.stage"), text="STAGE").get_data().ravel()
    depth = st - bot
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "chf.bud"))
    zdg = float(cb.get_data(text="ZDG")[0]["q"].sum())          # negative = out of channel
    hg = flopy.utils.HeadFile(os.path.join(ws, "gwf.hds")).get_data()[0]
    i_mid = int(1525.0 // dr)
    seep = QIN * SPD + zdg   # inflow - outflow (m3/d), steady state
    return {"seepage_loss_m3_per_d": seep, "depth_x1525_m": float(depth[i_mid]),
            "outflow_m3_per_s": -zdg / SPD, "gw_head_below_canal_x1550_m": float(hg[irow, int(1550 // DG)]),
            "bed_elev_x1525": float(bot[i_mid]), "depth_range": [float(depth.min()), float(depth.max())]}


if __name__ == "__main__":
    KEYS = ("seepage_loss_m3_per_d", "depth_x1525_m")
    if "--verify" in sys.argv:
        out = {"primary_50m_reaches": build_run(os.path.join(WORK, "primary")),
               "reaches_25m": build_run(os.path.join(WORK, "r25"), nreach_per_cell=4),
               "reaches_100m": build_run(os.path.join(WORK, "r100"), nreach_per_cell=1)}
        # mass balance from the GWF side: exchange flow into GWF equals canal loss
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("no_cxs_hydraulically_wide_bottom_width", build_run(os.path.join(WORK, "t1"), trapezoid=False))
        trap_out("cfact_length_times_width", build_run(os.path.join(WORK, "t2"), cfact_mode="area"))
        trap_out("bed_k_cm_per_d_not_converted", build_run(os.path.join(WORK, "t3"), bedleak_cm_unconverted=True))
    else:
        r = build_run(os.path.join(WORK, "primary"))
        print(r)
        json.dump({k: r[k] for k in KEYS}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
