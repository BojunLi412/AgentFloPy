"""XSB06: generates inputs/XSB06/pumping_record.csv (annual mean pumping rates of the three wells, 2000-2025, m3/h).
Synthetic record, fixed numbers.
Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python make_inputs.py
"""
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.abspath(os.path.join(HERE, "..", "..", "inputs", "XSB06"))


def record():
    rng = np.random.default_rng(606)
    years = np.arange(2000, 2026)
    shape = np.where(years <= 2012, 1.0 + 0.85 * (years - 2000) / 12.0, 1.85 - 0.60 * (years - 2012) / 13.0)   # rise to 2012, decline to 2025
    base = np.array([62.0, 46.0, 52.0])                                                                       # m3/h in 2000
    q = base[None, :] * shape[:, None] * (1.0 + rng.normal(0.0, 0.03, (len(years), 3)))
    q[0] = base
    return years, np.round(q, 1)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    years, q = record()
    with open(os.path.join(OUT, "pumping_record.csv"), "w") as f:
        f.write("year,pw1_m3_per_h,pw2_m3_per_h,pw3_m3_per_h\n")
        for y, r in zip(years, q):
            f.write(f"{y},{r[0]:.1f},{r[1]:.1f},{r[2]:.1f}\n")
    print("rows", len(years), "2000:", q[0], "max total %.1f in %d" % (q.sum(axis=1).max(), years[int(np.argmax(q.sum(axis=1)))]), "2025:", q[-1])
