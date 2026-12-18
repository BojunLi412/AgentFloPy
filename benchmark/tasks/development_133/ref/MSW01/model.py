"""MSW01 reference: steady losing channel (CHF, DISV1D) coupled to an unconfined alluvial aquifer (GWF)
through a CHF6-GWF6 exchange.  Model units: meters and days.

Options flags are used by the trap runs:
  time_conversion : DFW TIME_CONVERSION (86400 for days); None = default (seconds)
  cfact_mode      : 'length' (correct: channel length in the GWF cell) or 'area' (length * width)
  cxs             : True = rectangular section with vertical banks (CXS); False = hydraulically wide default
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from swio import (block, ims_text, read_dv, run, write_cxs, write_dfw, write_disv1d, write_exg, write_gwf,
                  write_ic, write_list_pkg, write_sim, write_swf_nam, write_swf_oc)

# aquifer
LX, LY, DX = 2000.0, 1500.0, 50.0
TOP, BOT = 20.0, 0.0
K_WEST, K_EAST = 20.0, 60.0         # m/d, boundary at x = 1000 m
RCH = 0.100 / 365.25                # m/d (100 mm/yr)
H_NORTH, H_SOUTH = 9.0, 8.0         # m
# channel
ROW_CH = 15                         # GWF row (1-based) containing the channel, y = 775 m
Z0, Z1 = 13.0, 11.0                 # bed elevation at x = 0 and x = 2000 m
WCH, BANK, N_MAN = 2.5, 2.0, 0.040  # m, m, s m^-1/3
QIN = 0.25 * 86400.0                # m3/d
LAKE = 11.6                         # m, stage held in the last channel cell
KBED, BBED = 0.5, 0.5               # m/d, m
OBS = (10, 25)                      # (row, col) of observation well, x = 1225 m, y = 1025 m


def build(ws, dx=DX, time_conversion=86400.0, cfact_mode="length", cxs=True):
    ws = Path(ws)
    ncol, nrow = int(round(LX / dx)), int(round(LY / dx))
    row_ch = int(round((LY - 775.0) / dx + 0.5))
    xc = (np.arange(ncol) + 0.5) * dx
    k = np.where(xc < 1000.0, K_WEST, K_EAST)[None, None, :] * np.ones((1, nrow, ncol))
    chd = {1: [f"1 1 {j + 1} {H_NORTH}" for j in range(ncol)] + [f"1 {nrow} {j + 1} {H_SOUTH}" for j in range(ncol)]}
    rch = {1: [f"1 {i + 1} {j + 1} {RCH:.10g}" for i in range(nrow) for j in range(ncol)]}
    write_gwf(ws, "gwf", 1, nrow, ncol, dx, dx, TOP, BOT, k, icelltype=1, strt=10.0, chd=chd, rch=rch)
    # channel: one CHF cell per GWF column along row_ch plus one lake cell beyond the aquifer edge
    nch = ncol + 1
    xch = (np.arange(nch) + 0.5) * dx
    bot = Z0 + (Z1 - Z0) * xch / LX
    verts = [(i * dx, 775.0) for i in range(nch + 1)]
    cells = [(0.5, [i + 1, i + 2]) for i in range(nch)]
    pk = [("DISV1D6", "chf.disv1d", "disv1d"), ("DFW6", "chf.dfw", "dfw"), ("IC6", "chf.ic", "ic"),
          ("OC6", "chf.oc", "oc"), ("FLW6", "chf.flw", "flw"), ("CHD6", "chf.chd", "chd")]
    if cxs:
        pk.append(("CXS6", "chf.cxs", "cxs"))
        write_cxs(ws, "chf.cxs", [[(0.0, BANK, 1.0), (0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (1.0, BANK, 1.0)]])
    write_swf_nam(ws, "chf", pk, newton=True)
    write_disv1d(ws, "chf.disv1d", verts, cells, WCH, bot)
    write_dfw(ws, "chf.dfw", N_MAN, idcxs=[1] * nch if cxs else None, time_conversion=time_conversion)
    write_ic(ws, "chf.ic", bot + 0.5)
    write_swf_oc(ws, "chf.oc", "chf")
    write_list_pkg(ws, "chf.flw", {1: [f"1 {QIN}"]})
    write_list_pkg(ws, "chf.chd", {1: [f"{nch} {LAKE}"]})
    bedleak = KBED / BBED
    cf = dx if cfact_mode == "length" else dx * WCH
    write_exg(ws, "chfgwf.exg", [f"{j + 1} 1 {row_ch} {j + 1} {bedleak} {cf}" for j in range(ncol)])
    write_sim(ws, [("CHF6", "chf.nam", "chf"), ("GWF6", "gwf.nam", "gwf")],
              exchanges=[("CHF6-GWF6", "chfgwf.exg", "chf", "gwf")],
              solutions=[("sim.ims", ["chf", "gwf"])], time_units="DAYS",
              ims_files={"sim.ims": ims_text(outer_dvclose=1e-7, rclose=1e-3, outer_maximum=500,
                                             inner_maximum=500, linear="BICGSTAB")})
    run(ws)
    return extract(ws, nrow, ncol, dx)


def extract(ws, nrow, ncol, dx):
    import flopy
    ws = Path(ws)
    cb = flopy.utils.CellBudgetFile(str(ws / "chf.bud"), precision="double")
    q_lake = -cb.get_data(text="CHD")[-1]["q"].sum()            # m3/d leaving the channel
    q_in = cb.get_data(text="FLW")[-1]["q"].sum()
    leak = q_in - q_lake                                         # steady: inflow - outflow
    h = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data()[0]
    x, y = 1225.0, 1025.0
    r, c = int((LY - y) // dx), int(x // dx)
    _, v = read_dv(ws / "chf.stg")
    return {"leak": leak, "q_lake": q_lake, "h_obs": float(h[r, c]), "stage": v[-1][2]}


def answer_from(o):
    return {"channel_leakage_m3_per_d": float(o["leak"]),
            "discharge_to_lake_m3_per_s": float(o["q_lake"] / 86400.0),
            "head_obs_well_m": float(o["h_obs"])}


if __name__ == "__main__":
    here = Path(__file__).parent
    o = build(here / "run")
    ans = answer_from(o)
    (here / "answer.json").write_text(json.dumps(ans, indent=2))
    print(ans)
