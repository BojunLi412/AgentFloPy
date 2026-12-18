"""MSU02 inputs: the 20 parameter sets of the Dunmore plume model (fixed seed). Writes inputs/MSU02/ensemble.csv.

The sets are the first 20 rows of the 40-row Latin hypercube sample of the first build (same seed, same values): the
second review found the 40-set workflow too slow on a compute-node core, so the ensemble was halved (NOTES.md)."""
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parents[2] / "inputs" / "MSU02"
N = 40          # size of the Latin hypercube sample
N_WRITE = 20    # rows written to the file


def lhs(rng, n):
    return (rng.permutation(n) + rng.random(n)) / n


if __name__ == "__main__":
    rng = np.random.default_rng(50502)
    u = np.column_stack([lhs(rng, N) for _ in range(4)])
    k = 10 ** (np.log10(35.0) + u[:, 0] * (np.log10(140.0) - np.log10(35.0)))   # ft/d, log-uniform 35-140
    n = 0.22 + u[:, 1] * 0.12                                                  # 0.22-0.34
    al = 10.0 + u[:, 2] * 50.0                                                 # ft, 10-60
    kd = 0.02 + u[:, 3] * 0.28                                                 # mL/g, 0.02-0.30
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "ensemble.csv", "w") as f:
        f.write("set,K_ft_per_d,porosity,alpha_L_ft,Kd_mL_per_g\n")
        for i in range(N_WRITE):
            f.write(f"{i + 1},{k[i]:.2f},{n[i]:.3f},{al[i]:.1f},{kd[i]:.3f}\n")
    print(open(OUT / "ensemble.csv").read()[:400])
