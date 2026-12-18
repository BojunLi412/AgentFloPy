"""Generate XPS03 inputs: lower-aquifer hydrograph at the extensometer site and the interbed inventory.
HIDDEN ISSUE (by design): hydrograph.csv labels the depth-to-water column in feet, but the values are metres.
The task text states that in 1950 the lower-aquifer head equalled the upper-aquifer water table (100 ft amsl,
land surface 120 ft amsl, i.e. depth 20 ft); the file shows 6.10 -> the column is in metres."""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "inputs", "XPS03")
FT = 0.3048

# true lower-aquifer head (ft amsl) at the annual autumn measurement (1 October)
KNOTS = {1950: 100.0, 1956: 40.0, 1962: -30.0, 1968: -85.0, 1974: -120.0, 1977: -158.0, 1980: -95.0,
         1984: -40.0, 1990: -25.0, 1996: -55.0, 2002: -90.0, 2007: -120.0, 2011: -140.0, 2014: -185.0,
         2016: -205.0, 2018: -150.0, 2020: -110.0}


def true_heads():
    years = np.arange(1950, 2021)
    ky = np.array(sorted(KNOTS))
    kv = np.array([KNOTS[k] for k in ky])
    h = np.interp(years, ky, kv)
    rng = np.random.default_rng(7)
    h[1:] = h[1:] + rng.normal(0.0, 3.0, len(h) - 1)  # measurement scatter (1950 exact)
    return years, np.round(h, 1)


def main():
    os.makedirs(OUT, exist_ok=True)
    years, h = true_heads()
    dtw_ft = 120.0 - h
    dtw_m = np.round(dtw_ft * FT, 2)       # the file actually holds metres ...
    df = pd.DataFrame({"date": [f"{y}-10-01" for y in years], "depth_to_water_ft": dtw_m})  # ... labelled ft
    df.to_csv(os.path.join(OUT, "hydrograph.csv"), index=False)
    inv = pd.DataFrame({
        "unit": ["confining_clay", "lower_upper_nodelay", "lower_upper_delay", "lower_lower_nodelay",
                 "lower_lower_delay"],
        "top_ft_amsl": [20.0, -40.0, -40.0, -400.0, -400.0],
        "bottom_ft_amsl": [-40.0, -400.0, -400.0, -520.0, -520.0],
        "interbed_type": ["aquitard (model layers)", "no-delay", "delay", "no-delay", "delay"],
        "number_of_beds": [1, np.nan, 4, np.nan, 1],
        "thickness_each_ft": [60.0, np.nan, 25.0, np.nan, 25.0],
        "total_thickness_ft": [60.0, 72.0, 100.0, 24.0, 25.0],
        "Skv_per_ft": [1.5e-4, 2.0e-4, 2.0e-4, 2.0e-4, 2.0e-4],
        "Ske_per_ft": [1.0e-5, 8.0e-6, 8.0e-6, 8.0e-6, 8.0e-6],
        "Kv_ft_per_d": [2.0e-5, np.nan, 1.0e-5, np.nan, 1.0e-5],
        "porosity": [0.40, 0.40, 0.40, 0.40, 0.40],
    })
    inv.to_csv(os.path.join(OUT, "interbeds.csv"), index=False)
    print(df.head(), df.tail(3), inv, sep="\n")


if __name__ == "__main__":
    main()
