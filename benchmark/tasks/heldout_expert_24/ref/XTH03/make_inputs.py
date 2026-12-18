"""Generate inputs of XTH03 (Maple Plaza dry-cleaner chlorinated-ethene plume).

Writes tasks/heldout_expert_24/inputs/XTH03/:
  pce_source_history.csv   year, pce_dissolution_kg_per_yr   PCE mass dissolving from the DNAPL zone in that year
  wells.csv                id, type, x_m, y_m, top_screen_elev_m, bottom_screen_elev_m, rate_gpm, start_date
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XTH03"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = ["year,pce_dissolution_kg_per_yr"]
    for y in range(1988, 2030):
        if y < 2004:
            m = 50.0
        else:                                   # DNAPL depletion after 2003
            m = 50.0 * np.exp(-(y - 2003) / 12.0)
        rows.append(f"{y},{m:.2f}")
    (OUT / "pce_source_history.csv").write_text("\n".join(rows) + "\n")
    (OUT / "wells.csv").write_text(
        "id,type,x_m,y_m,top_screen_elev_m,bottom_screen_elev_m,rate_gpm,start_date\n"
        "PW-4,municipal supply,505.0,145.0,15.0,0.0,70,1995-01-01\n"
        "SW-1,sentinel monitoring,305.0,155.0,20.5,18.5,0,\n")
    print((OUT / "pce_source_history.csv").read_text()[:300])


if __name__ == "__main__":
    main()
