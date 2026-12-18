"""MCA01: generate the input files (zone map, observed heads, river gain) from the hidden true model + noise.

Run once:  python make_inputs.py     (fixed seed; rewrites tasks/coverage_94/inputs/MCA01/)
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

TRUE = [8.0, 45.0, 220.0]          # K sand (m/d), K gravel (m/d), recharge (mm/yr)  -- hidden
SEED = 5101
GAIN_SD = 1.5                      # L/s

# observation wells: name, x (m), y (m), accuracy class (sd in m)
WELLS = [("B-01", 430.0, 2710.0, 0.05), ("B-02", 1260.0, 2540.0, 0.05), ("B-03", 2380.0, 2760.0, 0.40),
         ("B-04", 3640.0, 2630.0, 0.05), ("B-05", 4520.0, 2470.0, 0.40), ("B-06", 760.0, 1840.0, 0.05),
         ("B-07", 1570.0, 1630.0, 0.40), ("B-08", 2540.0, 1930.0, 0.05), ("B-09", 4130.0, 1760.0, 0.05),
         ("B-10", 380.0, 960.0, 0.40), ("B-11", 1820.0, 840.0, 0.05), ("B-12", 2930.0, 1120.0, 0.05),
         ("B-13", 3760.0, 730.0, 0.40), ("B-14", 4570.0, 1050.0, 0.05)]


def zone_map():
    """Gravel palaeochannel (zone 2): a band about 700 m wide running from the north-west to the south-east."""
    z = np.ones((M.NROW, M.NCOL), dtype=int)
    for i in range(M.NROW):
        for j in range(M.NCOL):
            if abs(i - (4.0 + 0.45 * j)) <= 3.0:
                z[i, j] = 2
    return z


def main():
    M.INP.mkdir(parents=True, exist_ok=True)
    z = zone_map()
    np.savetxt(M.INP / "zones.csv", z, fmt="%d", delimiter=",")
    wells = np.array([(n, x, y, 0.0, sd) for n, x, y, sd in WELLS],
                     dtype=[("well", "U8"), ("x_m", float), ("y_m", float), ("head_m", float), ("sd_m", float)])
    s = M.forward(TRUE, z, wells, tag="truth")
    rng = np.random.default_rng(SEED)
    hobs = s["h"] + rng.normal(0.0, wells["sd_m"])
    gobs = s["gain"] + rng.normal(0.0, GAIN_SD)
    with open(M.INP / "heads.csv", "w") as f:
        f.write("well,x_m,y_m,head_m,sd_m\n")
        for w, h in zip(wells, hobs):
            f.write(f"{w['well']},{w['x_m']:.0f},{w['y_m']:.0f},{h:.2f},{w['sd_m']:.2f}\n")
    with open(M.INP / "river_gain.csv", "w") as f:
        f.write("gain_L_per_s,sd_L_per_s\n")
        f.write(f"{gobs:.1f},{GAIN_SD:.1f}\n")
    cells = [M.cell_of(w["x_m"], w["y_m"]) for w in wells]
    assert len(set(cells)) == len(cells)
    print("true heads", np.round(s["h"], 3), "true gain", round(s["gain"], 3), "hmin", s["hmin"])
    print("zone of wells", [int(z[c]) for c in cells], "n gravel cells", int((z == 2).sum()))
    print("zone PW1", z[M.PW1[0] - 1, M.PW1[1] - 1], "zone PW2", z[M.cell_of(*M.PW2_XY)])


if __name__ == "__main__":
    main()
