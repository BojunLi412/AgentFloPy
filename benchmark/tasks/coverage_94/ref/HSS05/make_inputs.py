"""HSS05: writes the two input files the solver receives (tasks/coverage_94/inputs/HSS05/).
    flood_hydrograph.csv : time_h, river_stage_ft   (forecast flood wave, 240 h)
    relief_wells.csv     : well, x_ft, y_ft, screen_top_elev_ft, screen_bottom_elev_ft, outlet_elev_ft, status
Nothing in these files is wrong or missing (the task has no hidden data problem)."""
import sys
from pathlib import Path
sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS

OUT = INPUTS / "HSS05"

# forecast hydrograph at the river bank: hours after the start of the rise, stage in ft (project datum)
HYDRO = [(0, 8.0), (3, 8.6), (6, 10.9), (9, 15.8), (12, 22.4), (15, 28.0), (18, 31.0), (21, 30.2), (24, 28.3),
         (30, 24.6), (36, 21.6), (48, 17.3), (60, 14.4), (72, 12.4), (96, 10.2), (120, 9.1), (168, 8.3), (240, 8.0)]

# relief wells on the line x = 475 ft, 150 ft apart, numbered from the north (upstream) end
WELLS = [("RW-1", 475.0, 1275.0, "in service"), ("RW-2", 475.0, 1125.0, "in service"),
         ("RW-3", 475.0, 975.0, "in service"), ("RW-4", 475.0, 825.0, "capped"),
         ("RW-5", 475.0, 675.0, "in service"), ("RW-6", 475.0, 525.0, "in service"),
         ("RW-7", 475.0, 375.0, "in service"), ("RW-8", 475.0, 225.0, "in service")]
SCREEN_TOP, SCREEN_BOT, OUTLET = 0.0, -40.0, 11.0


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "flood_hydrograph.csv", "w") as f:
        f.write("time_h,river_stage_ft\n")
        for t, s in HYDRO:
            f.write(f"{t:d},{s:.1f}\n")
    with open(OUT / "relief_wells.csv", "w") as f:
        f.write("well,x_ft,y_ft,screen_top_elev_ft,screen_bottom_elev_ft,outlet_elev_ft,status\n")
        for w, x, y, st in WELLS:
            f.write(f"{w},{x:.1f},{y:.1f},{SCREEN_TOP:.1f},{SCREEN_BOT:.1f},{OUTLET:.1f},{st}\n")
    print("written:", sorted(p.name for p in OUT.iterdir()))


if __name__ == "__main__":
    main()
