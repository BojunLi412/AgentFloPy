"""HCA03: generate the grid spacing file and the drawdown observations from the hidden true model + noise."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

TRUE = [85.0, 1.5e-4, 0.02]        # K aquifer (ft/d), storativity (-), Kv clay (ft/d)  -- hidden
SEED = 5301
SD = 0.03                          # ft, measurement noise
TIMES = [1, 2, 3, 5, 7, 10, 15, 20, 30, 45, 60, 90, 120, 180, 240, 360, 480, 720, 960, 1440, 1920, 2400, 2880]
MANUAL = [30, 60, 120, 240, 480, 960, 1440, 2400, 2880]      # OW-3 was dipped by hand at these times only


def main():
    M.INP.mkdir(parents=True, exist_ok=True)
    half = np.round(2.0 * 1.3 ** np.arange(1, 31), 2)        # 30 cells each side of the 2 ft centre cell
    w = np.concatenate([half[::-1], [2.0], half])
    with open(M.INP / "grid_spacing.csv", "w") as f:
        f.write("width_ft\n")
        f.writelines(f"{x:.2f}\n" for x in w)
    w, _ = (np.loadtxt(M.INP / "grid_spacing.csv", skiprows=1), None)
    s = M.forward(TRUE, w, TIMES, tag="truth")
    rng = np.random.default_rng(SEED)
    rows = []
    for name in ("OW-1", "OW-2", "OW-3"):
        times = MANUAL if name == "OW-3" else TIMES
        for t in times:
            i = TIMES.index(t)
            rows.append((name, t, s[name.replace("-", "")][i] + rng.normal(0.0, SD)))
    with open(M.INP / "drawdown.csv", "w") as f:
        f.write("well,time_min,drawdown_ft\n")
        f.writelines(f"{n},{t},{d:.2f}\n" for n, t, d in rows)
    print("grid half-width ft", w.sum() / 2, "largest cell", w.max())
    for name in ("OW-1", "OW-2", "OW-3", "HOLLIS"):
        print(name, "cell", M.cell_of(w, *M.WELLS[name]), np.round(s[name.replace("-", "")], 2))
    print("TW1 L3", np.round(s["TW1L3"], 2)); print("TW1 L1", np.round(s["TW1L1"], 4))
    print("rows", len(rows))


if __name__ == "__main__":
    main()
