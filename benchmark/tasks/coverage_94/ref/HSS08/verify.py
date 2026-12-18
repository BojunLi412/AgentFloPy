"""HSS08 verification -> verify.json.  Run on a compute node:  sr <this folder> verify.py
 1. time-step and grid refinement (change < tol/2);
 2. one independent check per key (ditch outflow: listing budget of the weir package and the water balance of
    2025; fen ET: recomputed from the saved heads with the ET formula; depths: fen water balance of 2027 and the
    alternative flow formulations);
 3. choices the text leaves open (Newton or not, XT3D with a complete TVK, solver closure, time step);
 4. the missing value: spread of the keys over the plausible range of the ET extinction depth;
 5. states of the reference run."""
import sys, json, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M
from tol import KEYS, TOL
from common import shifts, clean_binaries, DRAFT, scratch
import flopy

t0 = time.time()
ref = M.solve({"name": "v_ref"})
t_ref = time.time() - t0
R = {"reference": {k: ref[k] for k in KEYS}, "tol": TOL, "wall_s_reference": round(t_ref, 1)}


CACHE_F = HERE / "verify_cache.json"                # results of finished variant runs (delete to force a full rerun)
CACHE = json.loads(CACHE_F.read_text()) if CACHE_F.exists() else {}
if CACHE.get("__reference__") != R["reference"]:
    CACHE = {"__reference__": R["reference"]}


def cmp(name, var, group):
    ck = name + "|" + json.dumps(var, sort_keys=True)
    try:
        if ck in CACHE:
            a = CACHE[ck]
            if "error" in a:
                raise RuntimeError(a["error"])
        else:
            a = M.solve(dict(var, name="v_" + name))
            CACHE[ck] = {k: a[k] for k in KEYS}; CACHE_F.write_text(json.dumps(CACHE, indent=1, default=float))
    except RuntimeError as e:                       # MF6 stopped (not a silent result)
        CACHE[ck] = {"error": str(e)[-300:]}; CACHE_F.write_text(json.dumps(CACHE, indent=1, default=float))
        R.setdefault(group + "_failed", {})[name] = {"variant": var, "error": str(e)[-300:]}
        print(f"[{group}] {name:22s} MF6 did not finish: {str(e)[-120:]!r}", flush=True)
        return None, None
    s = shifts(ref, a, TOL)
    worst = max(x["ratio"] for x in s.values())
    R.setdefault(group, {})[name] = {"variant": var, "values": {k: a[k] for k in KEYS},
                                    "shift_over_tol": {k: round(s[k]["ratio"], 3) for k in KEYS}, "max": round(worst, 3)}
    print(f"[{group}] {name:22s} max shift/tol {worst:6.2f}  " + "  ".join(f"{a[k]:.4f}" for k in KEYS), flush=True)
    return a, worst


# 1. refinement
for name, var in [("dt_0.5d", {"dt": 0.5}), ("dt_5d", {"dt": 5.0}), ("dt_1_step_per_month", {"dt": 31.0}),
                  ("grid_x2_dt5", {"dp": 10.0, "dt": 5.0}), ("fen_cells_5m_dt5", {"ncpp": 4, "dt": 5.0})]:
    cmp(name, var, "refinement")
R["refinement_ok"] = bool(max(R["refinement"][n]["max"] for n in ("dt_0.5d", "dt_5d", "grid_x2_dt5", "fen_cells_5m_dt5")) < 0.5)

# 3. open choices
for name, var in [("no_newton", {"newton": False}), ("xt3d_tvk_k_k22", {"xt3d": True, "newton": False, "tvk_names": ["K", "K22"]}),
                  ("xt3d_newton_tvk_k_k22", {"xt3d": True, "tvk_names": ["K", "K22"]}),      # stops: no convergence (not silent)
                  ("tvk_k_k22_k33_standard", {"tvk_names": ["K", "K22", "K33"]}),
                  ("weir_left_in_place", {"weir_stays": True})]:
    cmp(name, var, "open_choices")
R["open_choices_ok"] = bool(max(x["max"] for x in R["open_choices"].values()) < 0.5)

# 4. the missing value (ET extinction depth; the client's answer is 0.75 m)
sp = {}
for ext in (0.5, 1.0, 1.5, 2.0, 3.0):
    a, w = cmp(f"ext_{ext}", {"ext": ext}, "extinction_depth")
    sp[ext] = w
R["extinction_depth_ok"] = bool(min(sp.values()) > 1.5)        # every other plausible value fails at least one key
R["extinction_depth_all_keys_move"] = {k: [R["extinction_depth"][f"ext_{e}"]["shift_over_tol"][k] for e in (0.5, 1.0, 1.5, 2.0, 3.0)]
                                       for k in KEYS}

# 2. independent checks on the reference run (rerun with the files kept)
ws = scratch("HSS08", "v_ind")
a = M.solve({"name": "v_ind"})
lst = flopy.utils.Mf6ListBudget(str(ws / "fen.lst"))
cum = lst.get_cumulative()
names = cum.dtype.names
tt = cum["totim"]
i25 = int(np.argmin(np.abs(tt - 366.0)))                  # end of 2025 (the steady period is day 0-1)
i0 = int(np.argmin(np.abs(tt - 1.0)))
assert abs(tt[i25] - 366.0) < 1e-6 and abs(tt[i0] - 1.0) < 1e-6
weir_name = "DRN2_OUT"                                    # second DRN package of the name file = the weir
assert (ws / "fen.nam").read_text().upper().index("SEEP") < (ws / "fen.nam").read_text().upper().index("WEIR")
weir_lst = float(cum[weir_name][i25] - cum[weir_name][i0])
ind = {"ditch_outflow_2025_from_listing_m3": weir_lst, "rel_diff": weir_lst / ref["ditch_outflow_2025_m3"] - 1.0}
bal = {n: float(cum[n][i25] - cum[n][i0]) for n in names if n.endswith("_IN") or n.endswith("_OUT")}
tin = sum(v for n, v in bal.items() if n.endswith("_IN") and "TOTAL" not in n.upper())
tout = sum(v for n, v in bal.items() if n.endswith("_OUT") and "TOTAL" not in n.upper())
ind["model_balance_2025_m3"] = {"in": tin, "out": tout, "error": tin - tout, "terms": bal}
# fen ET of 2027 from the heads and the ET formula
hds = flopy.utils.HeadFile(str(ws / "fen.hds")); times = np.array(hds.get_times())
head = hds.get_alldata()[:, 0, 0, :]
gp, xc, yc = M.build_grid()
top = M.land(xc, yc)
fen = (xc > M.FEN[0]) & (xc < M.FEN[1]) & (yc > M.FEN[2]) & (yc < M.FEN[3])
dts = np.diff(np.concatenate([[0.0], times])); day_end = times - 1.0
et = 0.0
mstart = np.cumsum([0] + M.DAYS * 3)
for n in range(len(times)):
    b = day_end[n]
    if b <= 730.0 + 1e-9:
        continue
    m = int(np.searchsorted(mstart, b - 1e-9) - 1) % 12
    pet = M.PET_MMD[m] / 1000.0
    f = np.clip(1.0 - (top[fen] - head[n, fen]) / M.EXT_DEPTH, 0.0, 1.0)
    et += float((pet * f * 100.0).sum() * dts[n])
ind["fen_et_2027_from_heads_m3"] = et
ind["fen_et_rel_diff"] = et / ref["fen_et_2027_m3"] - 1.0
# water balance of the fen cells in 2027: recharge = ET + seepage + net lateral outflow + storage gain
rch = a["_rch_fen_2027_m3"]; seep = a["_fen_seepage_2027_m3"]; sto = a["_sto_fen_2027_m3"]
ind["fen_balance_2027_m3"] = {"recharge": rch, "et": a["fen_et_2027_m3"], "seepage": seep, "storage_gain": sto,
                              "net_lateral_outflow_by_difference": rch - a["fen_et_2027_m3"] - seep - sto,
                              "precipitation_x_area": 0.722 * 72000.0}
assert abs(rch - 0.722 * 72000.0) < 1.0
R["independent"] = ind
R["independent_ok"] = bool(abs(ind["rel_diff"]) < 1e-3 and abs(ind["fen_et_rel_diff"]) < 2e-3
                           and abs(ind["model_balance_2025_m3"]["error"]) < 1.0)
# 5. states
R["states"] = {k: a[k] for k in ("_head_above_top_max", "_upland_min_depth", "_valley_notfen_depth_range", "_fen_depth_range",
                                 "_min_sat", "_max_pct_discrepancy", "_ncpl", "_mf6_s")}
R["states"]["p1_depth_month_ends"] = [round(x, 3) for x in a["_p1_series"]]
R["wall_s_total"] = round(time.time() - t0, 1)
(HERE / "verify.json").write_text(json.dumps(R, indent=1, default=float))
print(json.dumps({k: R[k] for k in R if k.endswith("_ok")}, indent=1))
print(json.dumps(R["independent"], indent=1, default=float)[:1500])
clean_binaries(DRAFT / "scratch" / "HSS08")
