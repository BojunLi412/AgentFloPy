"""MCA02: generate the K field and the bromide observations from the hidden true model + noise (fixed seeds)."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import model as M  # noqa: E402

TRUE = [2.2, 0.31]                 # alpha_L (m), porosity -- hidden
SEED_K, SEED_NOISE = 5201, 5202
SAMPLE_DAYS = np.arange(10.0, 150.1, 5.0)          # 29 sampling days, both wells


def k_field():
    """Smooth log-normal field, geometric mean 15 m/d, sd of ln K about 0.45, longer correlation along the flow."""
    rng = np.random.default_rng(SEED_K)
    w = gaussian_filter(rng.normal(size=(M.NROW + 40, M.NCOL + 80)), sigma=(2.5, 7.0))[20:-20, 40:-40]
    w = (w - w.mean()) / w.std()
    return np.round(15.0 * np.exp(0.45 * w), 2)


def main():
    M.INP.mkdir(parents=True, exist_ok=True)
    k = k_field()
    np.savetxt(M.INP / "k_field.csv", k, fmt="%.2f", delimiter=",")
    s = M.forward(TRUE, k, tag="truth")
    rng = np.random.default_rng(SEED_NOISE)
    rows = []
    for w in ("MW-1", "MW-2"):
        c = M.at_times(s, w, SAMPLE_DAYS)
        sd = 0.05 * c + 0.10
        cobs = c + rng.normal(0.0, sd)
        for d, ct, co in zip(SAMPLE_DAYS, c, cobs):
            if co < M.DL:
                rows.append((w, d, M.DL, 1, 0.10))                     # non-detect: field holds the reporting limit
            else:
                co = round(co, 2)
                rows.append((w, d, co, 0, round(0.05 * co + 0.10, 3)))  # sd from the reported value
    with open(M.INP / "bromide.csv", "w") as f:
        f.write("well,day,conc_mg_L,nd,sd_mg_L\n")
        for w, d, c, nd, sd in rows:
            f.write(f"{w},{d:.0f},{c:.2f},{nd},{sd:.3f}\n")
    print("K min/geo-mean/max", k.min(), np.exp(np.log(k).mean()), k.max(), "sd lnK", np.log(k).std())
    for w in ("MW-1", "MW-2"):
        print(w, np.round(M.at_times(s, w, SAMPLE_DAYS), 2))
    print("n rows", len(rows), "n detects", sum(1 for r in rows if r[3] == 0))


if __name__ == "__main__":
    main()
