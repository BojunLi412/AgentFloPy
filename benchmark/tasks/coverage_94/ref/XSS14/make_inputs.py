"""XSS14: writes everything the solver receives into tasks/coverage_94/inputs/XSS14/.

  model/                    the delivered steady flow model (MODFLOW 6 text input; present-day conditions with the
                            irrigation wells; starting heads = the converged present-day heads)
  sample_wells.csv          the monitoring wells sampled for carbon-14 (coordinates in km, screen elevation in m)
  hydrogeologic_units.csv   the hydrogeologic unit of every model cell

Run:  python make_inputs.py      (about 10 s)
"""
from __future__ import annotations
import csv, shutil, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import INPUTS, scratch, run_mf6, clean_binaries
import build_basin as bb

TID = "XSS14"
# closure criteria of the delivered model (those of the survey's present-day run)
DELIVERED_IMS = dict(outer_dvclose=0.5, outer_maximum=100, inner_maximum=100, inner_dvclose=0.25,
                     rcloserecord=[2.0e5, "strict"], linear_acceleration="bicgstab", under_relaxation="dbd",
                     under_relaxation_theta=0.7, under_relaxation_kappa=0.1, under_relaxation_gamma=0.2,
                     under_relaxation_momentum=0.0, relaxation_factor=0.97)
# monitoring wells: name, x (km), y (km), elevation of the screen midpoint (m)
SAMPLE_WELLS = [("MW-1", 9.4, 15.6, 1150.0), ("MW-2", 16.3, 6.4, 1205.0), ("MW-3", 18.6, 11.3, 905.0),
                ("MW-4", 22.4, 16.6, 1120.0), ("MW-5", 26.4, 9.6, 1010.0), ("MW-6", 27.6, 12.4, 1180.0),
                ("MW-7", 24.6, 5.4, 640.0), ("MW-8", 30.3, 13.7, 1165.0), ("MW-9", 30.4, 9.6, 760.0),
                ("MW-10", 11.4, 18.6, 700.0)]


def present_day_heads(g):
    """Converged heads of the present-day model (tight closure), used as the starting heads of the delivered model."""
    import flopy
    ws = scratch(TID, "make_inputs_presentday")
    zl = g["land"][g["row"], g["col"]]
    bb.write_gwf(ws, g, strt=np.clip(zl - 6.0, 1244.0, 1300.0), wells=True, ims="tight")
    run_mf6(ws)
    h = flopy.utils.HeadFile(ws / "alkali.hds").get_data().ravel()
    clean_binaries(ws)
    return np.round(h, 3)


def main():
    g = bb.build_grid(1, 1)
    out = INPUTS / TID
    if (out / "model").exists():
        shutil.rmtree(out / "model")
    (out / "model").mkdir(parents=True)
    strt = present_day_heads(g)
    sim, st = bb.write_gwf(out / "model", g, strt=strt, wells=True, ims=DELIVERED_IMS)
    with open(out / "sample_wells.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["well", "x_km", "y_km", "screen_mid_elev_m"])
        for r in SAMPLE_WELLS:
            w.writerow(r)
    with open(out / "hydrogeologic_units.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["node", "unit"])
        for n in range(g["nodes"]):
            w.writerow([n + 1, bb.UNITS[int(g["lay"][n])]])
    # the delivered model must run as it is, converged, with a sane state
    import flopy
    ws = scratch(TID, "make_inputs_check")
    shutil.copytree(out / "model", ws, dirs_exist_ok=True)
    t = run_mf6(ws)
    lst = (ws / "alkali.lst").read_text()
    i = lst.rfind("PERCENT DISCREPANCY")
    disc = float(lst[i:].split("=")[1].split()[0])
    h = flopy.utils.HeadFile(ws / "alkali.hds").get_data().ravel()
    topn = g["topnode"][g["topnode"] >= 0]
    flood = float((h[topn] - g["top"][topn]).max())
    print(f"delivered model: {t:.2f} s, budget discrepancy {disc} %, max |head - starting head| {np.abs(h - strt).max():.4f} m, "
          f"highest water table {flood:.2f} m relative to land, smallest saturated thickness {(h - g['bot']).min():.1f} m")
    assert abs(disc) < 0.005 and flood < 0 and (h - g["bot"]).min() > 5.0
    clean_binaries(ws)
    size = sum(p.stat().st_size for p in out.rglob("*") if p.is_file())
    print("nodes", g["nodes"], "nja", g["nja"], "inputs size (MB)", round(size / 1e6, 2))
    print({k: len(v) for k, v in st.items()})


if __name__ == "__main__":
    main()
