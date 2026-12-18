"""XSS16: generate the delivered ("calibrated") flow model of Marram Slack and the data files of the request.

    python make_inputs.py            -> writes tasks/coverage_94/inputs/XSS16/{model/*, rain_chloride.csv, initial_chloride.csv,
                                        report_points.csv} and ref/XSS16/site.json (builder-side description)

The delivered simulation is a GWF model on a Voronoi DISV grid (one layer):
  LAK   the pond (vertical connections, outlet weir that spills off site)
  UZF   the dune upland (unsaturated zone, ET from the root zone)
  RCHA  rain on the wet fringe around the pond (array based, time-array series)
  EVTA  phreatophyte transpiration from shallow groundwater in the fringe (array based, time-array series,
        cover fraction as multiplier)
  DRN   the seepage zone at the foot of the dune slope; MVR sends part of every drain's water to the pond
  GHB   regional inflow (east) and outflow towards the coast (west)
Stress period 1 is a one-day steady state (30 Sep 2021, long-term mean climate); periods 2..25 are the months
October 2021 .. September 2023.
What is "wrong for the new purpose" in the delivered model (and only that):
  * TDIS: one time step per month (existing_model_setting)
  * IMS : OUTER_DVCLOSE 0.01 m etc. (solver_convergence; the request states the accuracy that is needed)
Everything is deterministic (no random numbers except a seeded field)."""
from __future__ import annotations
import json, shutil, sys
from pathlib import Path
import numpy as np

sys.path.insert(0, "/opt/agentflopy/Agent-FloPy-bench/tasks/coverage_94/drafts/special_sites")
from common import BENCH, REF, INPUTS, MF6, TRIANGLE, scratch, run_mf6, clean_binaries  # noqa: E402
import flopy  # noqa: E402
from flopy.utils.triangle import Triangle  # noqa: E402
from flopy.utils.voronoi import VoronoiGrid  # noqa: E402
from shapely.geometry import Polygon, Point, LineString  # noqa: E402

TID = "XSS16"
HERE = REF / TID
OUT = INPUTS / TID

# ----------------------------------------------------------------------------------------------- geometry
DOMAIN = [(0.0, 40.0), (130.0, 0.0), (340.0, 12.0), (520.0, 70.0), (545.0, 250.0), (470.0, 392.0), (250.0, 412.0),
          (65.0, 362.0), (-12.0, 205.0)]
EAST = [(520.0, 70.0), (545.0, 250.0), (470.0, 392.0)]          # regional inflow boundary (GHB_EAST)
WEST = [(65.0, 362.0), (-12.0, 205.0), (0.0, 40.0)]             # outflow boundary towards the coast (GHB_WEST)
POND_C = (232.0, 205.0)
FRINGE_W = 45.0                                                  # width of the wet fringe around the pond, m
BANK, TERRACE_Z, TERRACE_W = 100.55, 100.42, 30.0                # land surface at the pond bank / on the seepage terrace
K_SAND = 12.0                                                    # m/d
BEDLEAK = (0.004, 0.04)                                          # pond bed leakance 1/d: centre, + littoral
H_EAST, H_WEST, L_EAST, L_WEST = 101.05, 99.25, 600.0, 60.0
WEIR_INVERT, WEIR_WIDTH = 100.05, 0.25
UZ = dict(vks=0.9, thtr=0.05, thts=0.30, thti=0.08, eps=3.6, extdp=1.2, extwc=0.07, surfdep=0.10)
DRN_DEPTH, DRN_LEAK = 0.25, 2.0                                  # drain level below land surface (m); conductance per m2 (1/d)
EVT_DEPTH = 1.8


def pond_outline(n=48):
    """Kidney-shaped pond outline (about 125 m x 80 m)."""
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    r = 1.0 + 0.10 * np.cos(2 * th + 0.6) + 0.07 * np.sin(3 * th)
    x = POND_C[0] + 62.0 * r * np.cos(th)
    y = POND_C[1] + 40.0 * r * np.sin(th)
    return [(float(a), float(b)) for a, b in zip(x, y)]


MONTHS = ["2021-10", "2021-11", "2021-12", "2022-01", "2022-02", "2022-03", "2022-04", "2022-05", "2022-06", "2022-07",
          "2022-08", "2022-09", "2022-10", "2022-11", "2022-12", "2023-01", "2023-02", "2023-03", "2023-04", "2023-05",
          "2023-06", "2023-07", "2023-08", "2023-09"]
DAYS = [31, 30, 31, 31, 28, 31, 30, 31, 30, 31, 31, 30] * 2
# monthly climate, mm/d (rain; reference ET of short grass)
RAIN = [2.9, 3.3, 3.6, 3.1, 2.3, 2.0, 1.4, 1.4, 1.2, 1.0, 1.5, 2.0,
        2.2, 3.7, 2.8, 3.9, 2.6, 1.6, 1.9, 0.9, 1.4, 0.8, 1.2, 2.5]
PET = [1.2, 0.6, 0.4, 0.4, 0.7, 1.3, 2.2, 3.1, 3.7, 3.9, 3.3, 2.2,
       1.3, 0.6, 0.4, 0.5, 0.8, 1.4, 2.1, 3.3, 3.8, 4.1, 3.4, 2.1]
K_OPEN_WATER, K_PHREAT = 1.10, 1.25        # pond evaporation and phreatophyte potential ET relative to PET
# chloride of rain by season (the data file of the request), mg/L
SEASONS = [("2021-10-01", "2021-12-31", 14.0), ("2022-01-01", "2022-03-31", 19.0), ("2022-04-01", "2022-06-30", 8.0),
           ("2022-07-01", "2022-09-30", 5.0), ("2022-10-01", "2022-12-31", 12.0), ("2023-01-01", "2023-03-31", 22.0),
           ("2023-04-01", "2023-06-30", 9.0), ("2023-07-01", "2023-09-30", 6.0)]


def build_grid(ws: Path, amax_up=300.0, amax_fr=55.0, amax_pond=45.0):
    pond = pond_outline()
    pond_poly = Polygon(pond)
    fringe_poly = pond_poly.buffer(FRINGE_W, quad_segs=6)
    fringe = [(float(x), float(y)) for x, y in list(fringe_poly.exterior.coords)[:-1]]
    tri = Triangle(angle=30, model_ws=str(ws), exe_name=str(TRIANGLE))
    tri.add_polygon(DOMAIN)
    tri.add_polygon(fringe)
    tri.add_polygon(pond)
    tri.add_region((5.0, 60.0), 0, maximum_area=amax_up)
    tri.add_region((POND_C[0] + 62.0 + 0.5 * FRINGE_W, POND_C[1]), 1, maximum_area=amax_fr)
    tri.add_region(POND_C, 2, maximum_area=amax_pond)
    tri.build(verbose=False)
    vor = VoronoiGrid(tri)
    gp = vor.get_disv_gridprops()
    return gp, pond_poly, fringe_poly


def site(ws: Path, **gridkw) -> dict:
    """All arrays of the site on the grid (0-based cell order)."""
    gp, pond_poly, fringe_poly = build_grid(ws, **gridkw)
    ncpl = gp["ncpl"]
    verts = np.array([[v[1], v[2]] for v in gp["vertices"]])
    xc = np.array([c[1] for c in gp["cell2d"]]); yc = np.array([c[2] for c in gp["cell2d"]])
    polys = [Polygon(verts[list(c[4:])]) for c in gp["cell2d"]]
    area = np.array([p.area for p in polys])
    dom = Polygon(DOMAIN)
    assert abs(area.sum() - dom.area) < 1e-3 * dom.area, (area.sum(), dom.area)
    pts = [Point(x, y) for x, y in zip(xc, yc)]
    ispond = np.array([pond_poly.contains(p) for p in pts])
    dpond = np.array([0.0 if ip else pond_poly.exterior.distance(p) for ip, p in zip(ispond, pts)])
    isfringe = (~ispond) & (dpond <= FRINGE_W)
    isup = ~(ispond | isfringe)
    # land surface / pond bed
    th = np.arctan2((yc - POND_C[1]) / 40.0, (xc - POND_C[0]) / 62.0)
    rr = np.hypot((xc - POND_C[0]) / 62.0, (yc - POND_C[1]) / 40.0) / (1.0 + 0.10 * np.cos(2 * th + 0.6) + 0.07 * np.sin(3 * th))
    bed = 99.30 - 0.75 * np.clip(1.0 - rr ** 2, 0, 1)
    d = dpond
    ang = np.degrees(np.arctan2(yc - POND_C[1], xc - POND_C[0]))
    land = BANK + np.where(d < 60, 0.036 * d, 0.036 * 60 + 0.0075 * (d - 60))
    land += np.where(d > 70, 0.35 * np.sin(xc / 47.0) * np.cos(yc / 39.0) * np.clip((d - 70) / 40, 0, 1), 0.0)
    # seepage terrace at the foot of the dune slope on the up-gradient side of the pond
    interrace = (~ispond) & (d <= TERRACE_W) & (ang > -55.0) & (ang < 110.0)
    land = np.where(interrace, TERRACE_Z + 0.006 * d, land)
    top = np.where(ispond, bed, land)
    botm = 90.0 + 0.004 * xc + 0.6 * np.sin(yc / 95.0)
    # hydraulic conductivity: dune sand with a finer back-barrier unit in the south-west and organic silt at the pond
    k = K_SAND * np.exp(0.35 * np.sin(xc / 71.0 + 0.7) * np.cos(yc / 58.0))
    k = np.where((yc < 150 - 0.25 * xc + 60), 0.5 * k, k)            # finer sand south-west of an oblique line
    k = np.where(ispond, 0.5 * k, k)                                 # organic silt below the pond
    sy = np.where(isup, 0.25, 0.20)
    # boundary cells (cell centres of the Voronoi cells on the outline)
    east, west = LineString(EAST), LineString(WEST)
    domline = dom.exterior
    iseast = np.array([east.distance(p) < 1e-6 for p in pts])
    iswest = np.array([west.distance(p) < 1e-6 for p in pts])
    wlen = np.zeros(ncpl)
    for i in np.where(iseast | iswest)[0]:
        line = east if iseast[i] else west
        wlen[i] = polys[i].buffer(1e-6).intersection(line).length
    # seepage zone: fringe cells on the up-gradient (east and north-east) side at the foot of the dune slope
    isseep = interrace
    # phreatophyte cover fraction in the fringe (reed and willow carr; denser on the lee side)
    cover = np.where(isfringe, np.clip(0.95 - 0.012 * d + 0.25 * np.cos(np.radians(ang - 200.0)), 0.25, 1.0), 0.0)
    # lake bed leakance, 1/d: sandy littoral, organic mud in the middle
    bedleak = np.where(ispond, BEDLEAK[0] + BEDLEAK[1] * np.clip(rr, 0, 1) ** 4, 0.0)
    return dict(gp=gp, ncpl=ncpl, xc=xc, yc=yc, area=area, polys=polys, ispond=ispond, isfringe=isfringe, isup=isup, dpond=d,
                top=top, botm=botm, k=k, sy=sy, iseast=iseast, iswest=iswest, wlen=wlen, isseep=isseep, cover=cover,
                bedleak=bedleak, pond_poly=pond_poly, fringe_poly=fringe_poly)


def initial_chloride(s: dict) -> np.ndarray:
    """Initial chloride of groundwater, mg/L (the client's survey, interpolated to the cells)."""
    xc, yc, d = s["xc"], s["yc"], s["dpond"]
    c = 38.0 + 55.0 * np.exp(-(xc + 12.0) / 110.0)                       # brackish influence towards the coast (west)
    c += 60.0 * np.exp(-np.maximum(d, 0.0) / 28.0) * (~s["isup"])        # evapoconcentrated halo at the pond and fringe
    c += 9.0 * np.sin(xc / 37.0 + 1.1) * np.cos(yc / 43.0 - 0.4)
    return np.round(c, 1)


def tseries():
    """Times (days since 2021-09-30 00:00) and monthly values incl. the mean-climate value of the steady-state day."""
    t = [0.0, 1.0]
    for n in DAYS:
        t.append(t[-1] + n)
    w = np.array(DAYS[:12], float)
    mean = lambda a: float(np.sum(np.array(a[:12]) * w) / w.sum())  # noqa: E731
    rain = [round(mean(RAIN), 3)] + RAIN
    pet = [round(mean(PET), 3)] + PET
    return np.array(t), np.array(rain), np.array(pet)


def write_model(ws: Path, s: dict, nstp_month=1, ims=None, exe=str(MF6)):
    """Write the delivered flow simulation into ws (text files only)."""
    gp, ncpl = s["gp"], s["ncpl"]
    t, rain, pet = tseries()
    sim = flopy.mf6.MFSimulation(sim_name="marram", sim_ws=str(ws), exe_name=exe)
    pdata = [(1.0, 1, 1.0)] + [(float(n), (n if nstp_month == "daily" else int(nstp_month)), 1.0) for n in DAYS]
    flopy.mf6.ModflowTdis(sim, nper=len(pdata), perioddata=pdata, time_units="days", start_date_time="2021-09-30T00:00:00")
    ims = ims or dict(outer_dvclose=1e-2, outer_maximum=100, inner_maximum=100, inner_dvclose=1e-2, rcloserecord=1.0,
                      linear_acceleration="bicgstab")
    flopy.mf6.ModflowIms(sim, pname="ims", filename="marram.ims", print_option="summary", complexity="simple", **ims)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="marram", save_flows=True)
    flopy.mf6.ModflowGwfdisv(gwf, length_units="meters", nlay=1, ncpl=ncpl, nvert=gp["nvert"], top=np.round(s["top"], 3),
                             botm=np.round(s["botm"], 3).reshape(1, ncpl), vertices=gp["vertices"], cell2d=gp["cell2d"])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=1, k=np.round(s["k"], 3).reshape(1, ncpl), k33=np.round(0.1 * s["k"], 4).reshape(1, ncpl))
    flopy.mf6.ModflowGwfsto(gwf, iconvert=1, ss=1e-5, sy=s["sy"].reshape(1, ncpl), steady_state={0: True}, transient={1: True})
    h0 = np.clip(H_WEST + (H_EAST - H_WEST) * s["xc"] / 540.0, H_WEST, H_EAST)
    flopy.mf6.ModflowGwfic(gwf, strt=np.round(h0, 2).reshape(1, ncpl))
    # --- regional boundaries
    for name, mask, hb, lg in (("ghb_east", s["iseast"], H_EAST, L_EAST), ("ghb_west", s["iswest"], H_WEST, L_WEST)):
        spd = []
        for i in np.where(mask)[0]:
            cond = s["k"][i] * (hb - s["botm"][i]) * s["wlen"][i] / lg
            spd.append([(0, int(i)), hb, round(float(cond), 3)])
        flopy.mf6.ModflowGwfghb(gwf, pname=name, filename=f"marram.{name}", maxbound=len(spd), stress_period_data={0: spd},
                                save_flows=True)
    # --- seepage zone drains (part of the water is moved to the pond)
    seep = np.where(s["isseep"])[0]
    dspd = [[(0, int(i)), round(float(s["top"][i] - DRN_DEPTH), 3), round(float(DRN_LEAK * s["area"][i]), 2)] for i in seep]
    flopy.mf6.ModflowGwfdrn(gwf, pname="seep", filename="marram.drn", maxbound=len(dspd), stress_period_data={0: dspd},
                            mover=True, save_flows=True)
    # --- time series (mm/d, scaled to m/d in the files)
    ts_clim = dict(filename="climate.ts", timeseries=[(float(a), float(b), float(c), float(round(K_OPEN_WATER * c, 4)))
                                                       for a, b, c in zip(t, np.append(rain, rain[-1]), np.append(pet, pet[-1]))],
                   time_series_namerecord=["rain", "pet", "evap_pond"],
                   interpolation_methodrecord=["stepwise", "stepwise", "stepwise"], sfacrecord=[0.001, 0.001, 0.001])
    # --- pond
    pc = np.where(s["ispond"])[0]
    conn = [[0, j, (0, int(i)), "vertical", round(float(s["bedleak"][i]), 4), 0.0, 0.0, 0.0, 0.0] for j, i in enumerate(pc)]
    lak = flopy.mf6.ModflowGwflak(gwf, pname="pond", filename="marram.lak", nlakes=1, noutlets=1, ntables=0,
                                  time_conversion=86400.0, length_conversion=1.0, mover=True, save_flows=True,
                                  packagedata=[[0, 100.00, len(conn), "pond"]], boundnames=True, connectiondata=conn,
                                  outlets=[[0, 0, -1, "weir", WEIR_INVERT, WEIR_WIDTH, 0.0, 0.0]],
                                  perioddata={0: [[0, "rainfall", "rain"], [0, "evaporation", "evap_pond"]]},
                                  timeseries=ts_clim,
                                  observations={"marram.pond.obs.csv": [("pond_stage", "stage", (0,)),
                                                                         ("pond_outflow", "ext-outflow", (0,))]})
    # --- unsaturated zone of the dune upland
    up = np.where(s["isup"])[0]
    upd = [[j, (0, int(i)), 1, -1, UZ["surfdep"], UZ["vks"], UZ["thtr"], UZ["thts"], UZ["thti"], UZ["eps"]] for j, i in enumerate(up)]
    uper = {0: [[j, "rain", "pet", UZ["extdp"], UZ["extwc"], 0.0, 0.0, 0.0] for j in range(len(up))]}
    ts_uz = dict(ts_clim); ts_uz["filename"] = "climate_uzf.ts"
    flopy.mf6.ModflowGwfuzf(gwf, pname="upland", filename="marram.uzf", nuzfcells=len(up), ntrailwaves=15, nwavesets=60,
                            simulate_et=True, unsat_etwc=True, packagedata=upd, perioddata=uper, timeseries=ts_uz,
                            save_flows=True)
    # --- wet fringe: rain as recharge, phreatophyte ET from groundwater (array based, time-array series)
    fr = s["isfringe"].astype(float)
    tas_r = {"filename": "rain.tas", "time_series_namerecord": "rain", "interpolation_methodrecord": "stepwise",
             "sfacrecord": 0.001}
    tas_e = {"filename": "pet_phreat.tas", "time_series_namerecord": "petp", "interpolation_methodrecord": "stepwise",
             "sfacrecord": 0.001}
    for a, b, c in zip(t, np.append(rain, rain[-1]), np.append(pet, pet[-1])):
        tas_r[float(a)] = float(b)
        tas_e[float(a)] = float(round(K_PHREAT * c, 4))
    flopy.mf6.ModflowGwfrcha(gwf, pname="fringe_rain", filename="marram.rcha", auxiliary=["fringe"], auxmultname="fringe",
                             recharge="TIMEARRAYSERIES rain", aux={0: [fr]}, timearrayseries=tas_r, save_flows=True)
    flopy.mf6.ModflowGwfevta(gwf, pname="phreat", filename="marram.evta", auxiliary=["cover"], auxmultname="cover",
                             surface=np.round(s["top"], 3), depth=EVT_DEPTH, rate="TIMEARRAYSERIES petp",
                             aux={0: [np.round(s["cover"], 3)]}, timearrayseries=tas_e, save_flows=True)
    # --- mover: three quarters of every drain's water reaches the pond
    mper = [["seep", j, "pond", 0, "factor", 0.75] for j in range(len(seep))]
    flopy.mf6.ModflowGwfmvr(gwf, pname="mvr", filename="marram.mvr", maxmvr=len(mper), maxpackages=2,
                            packages=[("seep",), ("pond",)], perioddata={0: mper})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="marram.hds", budget_filerecord="marram.cbc",
                           saverecord=[("head", "last"), ("budget", "last")], printrecord=[("budget", "last")])
    sim.write_simulation(silent=True)
    return sim


def main():
    ws = scratch(TID, "make_inputs")
    s = site(ws)
    mdir = OUT / "model"
    if mdir.exists():
        shutil.rmtree(mdir)
    mdir.mkdir(parents=True)
    write_model(mdir, s)
    # data files of the request
    with open(OUT / "rain_chloride.csv", "w") as f:
        f.write("season_start,season_end,chloride_mg_per_L\n")
        for a, b, c in SEASONS:
            f.write(f"{a},{b},{c:g}\n")
    cl = initial_chloride(s)
    with open(OUT / "initial_chloride.csv", "w") as f:
        f.write("icell2d,x_m,y_m,chloride_mg_per_L\n")
        for i in range(s["ncpl"]):
            f.write(f"{i + 1},{s['xc'][i]:.2f},{s['yc'][i]:.2f},{cl[i]:.1f}\n")
    info = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in s.items()
            if k not in ("gp", "polys", "pond_poly", "fringe_poly")}
    info["pond_outline"] = pond_outline()
    (HERE / "site.json").write_text(json.dumps(info))
    n = dict(ncpl=s["ncpl"], pond=int(s["ispond"].sum()), fringe=int(s["isfringe"].sum()), upland=int(s["isup"].sum()),
             seep=int(s["isseep"].sum()), east=int(s["iseast"].sum()), west=int(s["iswest"].sum()),
             pond_area=float(s["area"][s["ispond"]].sum()), fringe_area=float(s["area"][s["isfringe"]].sum()),
             upland_area=float(s["area"][s["isup"]].sum()))
    print(json.dumps(n, indent=1))
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs size MB", round(size / 1e6, 3))


if __name__ == "__main__":
    main()
