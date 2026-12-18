"""HPX04 reference: rainfall-runoff on a paved/grassed plane with the MF6 OLF model (overland flow, DIS2D),
MF6 nightly build /opt/agentflopy/envs/mf6-develop/mf6 (OLF is refused by 6.8.1).
All input files written directly (flopy 3.11 has no OLF classes). Model time unit: minutes (required).
Rain hyetograph from a STEPWISE time series attached to PCP; transient storage (STO); outlet = ZDG on the
downslope edge. Note: ZDG does not apply the DFW TIME_CONVERSION, so its roughness is converted explicitly.
Graded: peak outflow (L/s) and the time (min) at which the falling limb drops below 100 L/s.
Run: python model.py | --verify | --traps
"""
import json, os, subprocess, sys
import numpy as np
import flopy

NIGHTLY = "/opt/agentflopy/envs/mf6-develop/mf6"
HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.join(os.environ.get("PX_WORK", "/tmp/scratchpad/work"), os.path.basename(HERE))

LX, LY = 600.0, 100.0          # plane: 600 m downslope (x), 100 m wide (y)
SLOPE = 0.01
Z_UP = 10.0
N_MAN = 0.15                   # s m^-1/3 (dense grass)
HYETO = [(0.0, 30.0), (20.0, 60.0), (40.0, 15.0), (60.0, 0.0), (180.0, 0.0)]   # (min, mm/h) stepwise
TEND = 180.0


def write(ws, name, txt):
    with open(os.path.join(ws, name), "w") as f:
        f.write(txt)


def build_run(ws, d=10.0, dt=0.5, tunit="minutes", sto=True, ts_method="STEPWISE", pcp_mm_per_h_unconverted=False,
              dfw_tconv=True, zdg_rough_converted=True):
    os.makedirs(ws, exist_ok=True)
    tsec = {"seconds": 1.0, "minutes": 60.0, "hours": 3600.0}[tunit]
    ncol, nrow = int(LX / d), int(LY / d)
    xc = (np.arange(ncol) + 0.5) * d
    bot = np.tile(Z_UP - SLOPE * xc, (nrow, 1))
    nstp = int(round(TEND * 60.0 / tsec / dt))
    perlen = TEND * 60.0 / tsec
    write(ws, "mfsim.nam", "BEGIN options\nEND options\nBEGIN timing\n  TDIS6 sim.tdis\nEND timing\n"
          "BEGIN models\n  OLF6 olf.nam olf\nEND models\nBEGIN exchanges\nEND exchanges\n"
          "BEGIN solutiongroup 1\n  IMS6 sim.ims olf\nEND solutiongroup\n")
    write(ws, "sim.tdis", f"BEGIN options\n  TIME_UNITS {tunit}\nEND options\nBEGIN dimensions\n  NPER 1\nEND dimensions\n"
          f"BEGIN perioddata\n  {perlen} {nstp} 1.0\nEND perioddata\n")
    write(ws, "sim.ims", "BEGIN options\nEND options\nBEGIN nonlinear\n  OUTER_DVCLOSE 1e-8\n  OUTER_MAXIMUM 300\n"
          "  UNDER_RELAXATION dbd\n  UNDER_RELAXATION_THETA 0.9\n  UNDER_RELAXATION_KAPPA 0.0001\n  UNDER_RELAXATION_GAMMA 0.0\n"
          "  BACKTRACKING_NUMBER 0\nEND nonlinear\nBEGIN linear\n  INNER_MAXIMUM 200\n  INNER_DVCLOSE 1e-10\n  INNER_RCLOSE 1e-8\n"
          "  LINEAR_ACCELERATION bicgstab\nEND linear\n")
    pk = ["  DIS2D6 olf.dis2d dis", "  DFW6 olf.dfw dfw", "  IC6 olf.ic ic"]
    if sto:
        pk.append("  STO6 olf.sto sto")
    pk += ["  PCP6 olf.pcp pcp", "  ZDG6 olf.zdg zdg", "  OC6 olf.oc oc"]
    write(ws, "olf.nam", "BEGIN options\n  SAVE_FLOWS\n  NEWTON\nEND options\nBEGIN packages\n" + "\n".join(pk) + "\nEND packages\n")
    rows = "\n".join("      " + " ".join(f"{v:.6f}" for v in bot[i]) for i in range(nrow))
    write(ws, "olf.dis2d", f"BEGIN options\n  LENGTH_UNITS meters\nEND options\nBEGIN dimensions\n  NROW {nrow}\n  NCOL {ncol}\nEND dimensions\n"
          f"BEGIN griddata\n  delr\n    CONSTANT {d}\n  delc\n    CONSTANT {d}\n  bottom\n    INTERNAL\n{rows}\nEND griddata\n")
    tc = tsec if dfw_tconv else 1.0
    write(ws, "olf.dfw", f"BEGIN options\n  SAVE_FLOWS\n" + (f"  TIME_CONVERSION {tc}\n" if tc != 1.0 else "")
          + f"END options\nBEGIN griddata\n  manningsn\n    CONSTANT {N_MAN}\nEND griddata\n")
    write(ws, "olf.ic", f"BEGIN griddata\n  strt\n    INTERNAL\n{rows}\nEND griddata\n")
    if sto:
        write(ws, "olf.sto", "BEGIN options\n  SAVE_FLOWS\nEND options\nBEGIN period 1\n  TRANSIENT\nEND period\n")
    # rain: mm/h -> m per model time unit
    f = 1.0e-3 / 3600.0 * (1.0 if pcp_mm_per_h_unconverted else tsec)   # trap: converted to m/s, model in minutes
    tsrows = "\n".join(f"  {t * 60.0 / tsec:.6f} {v * f:.10e}" for t, v in HYETO)
    write(ws, "rain.ts", f"BEGIN attributes\n  NAME rain\n  METHOD {ts_method}\nEND attributes\nBEGIN timeseries\n{tsrows}\nEND timeseries\n")
    cells = "\n".join(f"  {i + 1} {j + 1} rain" for i in range(nrow) for j in range(ncol))
    write(ws, "olf.pcp", f"BEGIN options\n  TS6 FILEIN rain.ts\n  SAVE_FLOWS\nEND options\nBEGIN dimensions\n  MAXBOUND {nrow * ncol}\nEND dimensions\n"
          f"BEGIN period 1\n{cells}\nEND period\n")
    rough = N_MAN / tsec if zdg_rough_converted else N_MAN
    zcells = "\n".join(f"  {i + 1} {ncol} 0 {d} {SLOPE} {rough:.10e}" for i in range(nrow))
    write(ws, "olf.zdg", f"BEGIN options\n  SAVE_FLOWS\nEND options\nBEGIN dimensions\n  MAXBOUND {nrow}\nEND dimensions\nBEGIN period 1\n{zcells}\nEND period\n")
    write(ws, "olf.oc", "BEGIN options\n  BUDGET FILEOUT olf.bud\n  STAGE FILEOUT olf.stage\nEND options\n"
          "BEGIN period 1\n  SAVE BUDGET ALL\n  SAVE STAGE LAST\nEND period\n")
    r = subprocess.run([NIGHTLY], cwd=ws, capture_output=True, text=True)
    assert "Normal termination" in r.stdout, r.stdout[-1500:]
    cb = flopy.utils.CellBudgetFile(os.path.join(ws, "olf.bud"))
    times = np.array(cb.get_times())
    q = np.array([-cb.get_data(text="ZDG", totim=t)[0]["q"].sum() for t in times])   # m3 per model time unit
    qls = q / tsec * 1000.0
    k = int(np.argmax(qls))
    tmin = times * tsec / 60.0
    vol = float(np.sum(q * np.diff(np.r_[0.0, times])))
    rainvol = sum((HYETO[i + 1][0] - HYETO[i][0]) * HYETO[i][1] for i in range(3)) / 60.0 * 1e-3 * LX * LY
    # recession: first time after the peak at which the outflow drops below 100 L/s (linear interpolation)
    t100 = None
    for i in (range(k + 1, len(qls)) if qls[k] >= 100.0 else []):
        if qls[i] < 100.0:
            t100 = float(tmin[i - 1] + (qls[i - 1] - 100.0) / (qls[i - 1] - qls[i]) * (tmin[i] - tmin[i - 1]))
            break
    return {"peak_outflow_L_per_s": float(qls[k]), "time_below_100Lps_after_peak_min": t100,
            "time_of_peak_min": float(tmin[k]),
            "outflow_volume_m3": vol, "rain_volume_m3": rainvol,
            "q_at_60min_L_per_s": float(np.interp(60.0, tmin, qls))}


KEYS = ("peak_outflow_L_per_s", "time_below_100Lps_after_peak_min")

if __name__ == "__main__":
    if "--verify" in sys.argv:
        out = {"primary_10m_dt0.5min": build_run(os.path.join(WORK, "primary")),
               "dt_0.25min": build_run(os.path.join(WORK, "dt025"), dt=0.25),
               "grid_5m": build_run(os.path.join(WORK, "d5"), d=5.0),
               "seconds_units": build_run(os.path.join(WORK, "sec"), tunit="seconds", dt=30.0)}
        json.dump(out, open(os.path.join(HERE, "verify.json"), "w"), indent=1)
        print(json.dumps(out, indent=1))
    elif "--traps" in sys.argv:
        def trap_out(name, res):
            dd = os.path.join(HERE, "traps", name); os.makedirs(dd, exist_ok=True)
            json.dump(res, open(os.path.join(dd, "trap_answer.json"), "w"), indent=1); print(name, res)
        trap_out("pcp_converted_to_m_per_s_not_m_per_min", build_run(os.path.join(WORK, "t1"), pcp_mm_per_h_unconverted=True))
        trap_out("ts_linear_interpolation", build_run(os.path.join(WORK, "t3"), ts_method="LINEAR"))
        trap_out("dfw_time_conversion_missing", build_run(os.path.join(WORK, "t4"), dfw_tconv=False))
        trap_out("zdg_roughness_not_converted", build_run(os.path.join(WORK, "t5"), zdg_rough_converted=False))
    else:
        r = build_run(os.path.join(WORK, "primary"))
        print(r)
        json.dump({k: r[k] for k in KEYS}, open(os.path.join(HERE, "answer.json"), "w"), indent=1)
