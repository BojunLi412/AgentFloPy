"""XSS16 self-review helper: rebuild every index set and number of the request from the text and the input files
alone, with code that shares nothing with model.py (plain text parsing, datetime, shapely), and compare with what
model.py builds.   python selfcheck.py  -> selfcheck.json"""
import calendar, csv, datetime as dt, json, re, sys
from pathlib import Path
import numpy as np
from shapely.geometry import Point, Polygon

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import INPUTS, REF
import model as M

INP = INPUTS / "XSS16"
MD = INP / "model"
res = {}


def block(path, name):
    txt = Path(path).read_text()
    m = re.search(r"BEGIN\s+" + name + r"[^\n]*\n(.*?)END\s+" + name, txt, re.S | re.I)
    return [ln.split() for ln in m.group(1).splitlines() if ln.strip() and not ln.strip().startswith("#")]


# --- time: text says time zero = 30 Sep 2021 00:00, a one-day first period, then the months Oct 2021 .. Sep 2023
t0 = dt.date(2021, 9, 30)
per = block(MD / "marram.tdis", "perioddata")
lengths = [float(p[0]) for p in per]
months = [(2021, 10), (2021, 11), (2021, 12)] + [(2022, m) for m in range(1, 13)] + [(2023, m) for m in range(1, 10)]
assert lengths == [1.0] + [float(calendar.monthrange(y, m)[1]) for y, m in months]
assert "2021-09-30" in (MD / "marram.tdis").read_text().lower()
end_of = lambda d: (d - t0).days + 1
res["model_time_end_of_2022-08-31"] = end_of(dt.date(2022, 8, 31))
res["model_time_end_of_2022-09-30"] = end_of(dt.date(2022, 9, 30))
res["model_time_end_of_2023-09-30"] = end_of(dt.date(2023, 9, 30))
assert (res["model_time_end_of_2022-08-31"], res["model_time_end_of_2022-09-30"], res["model_time_end_of_2023-09-30"]) == (336, 366, 731)
assert M.t_end_of(M.T_STAGE) == 336 and M.t_end_of(M.T_CL1) == 366 and M.t_end_of(M.T_CL2) == 731
assert sum(lengths) == 731
res["delivered_nstp"] = sorted(set(int(p[1]) for p in per))
# water year 2023 = stress periods 14..25 (Oct 2022 .. Sep 2023): 365 days from model time 366 to 731
assert sum(lengths[13:25]) == 365 and sum(lengths[:13]) == 366

# --- rain chloride per stress period from the season table (by calendar month)
seas = list(csv.DictReader(open(INP / "rain_chloride.csv")))
def rain_cl(y, m):
    d = dt.date(y, m, 15)
    hit = [float(r["chloride_mg_per_L"]) for r in seas
           if dt.date.fromisoformat(r["season_start"]) <= d <= dt.date.fromisoformat(r["season_end"])]
    assert len(hit) == 1
    return hit[0]
mine = [float(seas[0]["chloride_mg_per_L"])] + [rain_cl(y, m) for y, m in months]
assert mine == M.season_values(lengths)
res["rain_chloride_per_period"] = mine
# every season starts and ends on a stress-period boundary
for r in seas:
    assert dt.date.fromisoformat(r["season_start"]).day == 1
    e = dt.date.fromisoformat(r["season_end"]); assert e.day == calendar.monthrange(e.year, e.month)[1]

# --- grid and piezometer cells from the DISV text file
verts = {int(v[0]): (float(v[1]), float(v[2])) for v in block(MD / "marram.disv", "vertices")}
cells = block(MD / "marram.disv", "cell2d")
assert len(cells) == 1110
polys, centres = {}, {}
for c in cells:
    n = int(c[3]); polys[int(c[0])] = Polygon([verts[int(i)] for i in c[4:4 + n]]); centres[int(c[0])] = (float(c[1]), float(c[2]))
res["piezometer_cells_1based"] = {}
for name, (x, y) in {"p1": (156.0, 205.5), "p2": (410.5, 153.0)}.items():
    inside = [k for k, p in polys.items() if p.contains(Point(x, y))]
    nearest = min(centres, key=lambda k: (centres[k][0] - x) ** 2 + (centres[k][1] - y) ** 2)
    assert inside == [nearest]
    edge = polys[nearest].exterior.distance(Point(x, y))
    assert edge > 2.0                                   # the point is well inside its cell
    res["piezometer_cells_1based"][name] = {"icell2d": nearest, "distance_to_cell_edge_m": round(edge, 2)}
assert M.PZ == {"p1": (156.0, 205.5), "p2": (410.5, 153.0)}

# --- the initial-chloride file refers to the cell numbers of the DISV file
ic = list(csv.DictReader(open(INP / "initial_chloride.csv")))
assert [int(r["icell2d"]) for r in ic] == list(range(1, 1111))
assert max(abs(float(r["x_m"]) - centres[int(r["icell2d"])][0]) + abs(float(r["y_m"]) - centres[int(r["icell2d"])][1]) for r in ic) < 0.02
res["initial_chloride_range"] = [min(float(r["chloride_mg_per_L"]) for r in ic), max(float(r["chloride_mg_per_L"]) for r in ic)]

# --- the packages the text names, and their sizes
nam = [p for p in block(MD / "marram.nam", "packages")]
names = {p[2].lower(): p[0].upper() for p in nam}
assert names == {"disv": "DISV6", "npf": "NPF6", "sto": "STO6", "ic": "IC6", "ghb_east": "GHB6", "ghb_west": "GHB6", "seep": "DRN6",
                 "pond": "LAK6", "upland": "UZF6", "fringe_rain": "RCH6", "phreat": "EVT6", "mvr": "MVR6", "oc": "OC6"}
res["counts"] = {"ghb_east": len(block(MD / "marram.ghb_east", "period")), "ghb_west": len(block(MD / "marram.ghb_west", "period")),
                 "drains": len(block(MD / "marram.drn", "period")), "pond_connections": len(block(MD / "marram.lak", "connectiondata")),
                 "uzf_cells": len(block(MD / "marram.uzf", "packagedata"))}
mv = block(MD / "marram.mvr", "period")
assert len(mv) == res["counts"]["drains"] and all(r[0].lower() == "seep" and r[2].lower() == "pond" and float(r[5]) == 0.75 for r in mv)
out = block(MD / "marram.lak", "outlets")
assert len(out) == 1 and out[0][2] == "0" and out[0][3].lower() == "weir"        # spills out of the model
ims = (MD / "marram.ims").read_text().lower()
res["delivered_ims"] = {k: float(re.search(k + r"\s+(\S+)", ims).group(1)) for k in ("outer_dvclose", "inner_dvclose", "inner_rclose")}
size = sum(p.stat().st_size for p in INP.rglob("*") if p.is_file())
res["inputs_size_MB"] = round(size / 1e6, 3)
assert not [p for p in INP.rglob("*") if p.suffix.lower() in (".hds", ".cbc", ".grb", ".lst", ".bud", ".ucn", ".csv") and p.parent.name == "model"]
(REF / "XSS16" / "selfcheck.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
