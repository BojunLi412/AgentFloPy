"""XSI05 inputs: the delivered MF6 model of the island lens (tasks/coverage_94/inputs/XSI05/model/), the drought recharge
factors (recharge_factor.csv), the outline of the proposed boat channel (channel.geojson) and the island outline
(island.geojson, for orientation only).

Run:  python make_inputs.py          (needs the `triangle` executable of the flopy environment)

The delivered model: DISV (Voronoi) grid of the island and a ring of reef flat, 12 layers, GWF + BUY + GWT.
Salinity is carried as a fraction of sea water (sea water = 1).  As delivered it starts from an aquifer full of
sea water and simulates 20 years with the long-term recharge: its end state is today's lens.
"""
import json
import shutil
from pathlib import Path

import flopy
import numpy as np
from flopy.utils.triangle import Triangle
from flopy.utils.voronoi import VoronoiGrid
from shapely.geometry import Point, Polygon

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XSI05"
BIN = "/opt/agentflopy/envs/flopy/bin"
MF6 = f"{BIN}/mf6"

CX, CY = 1000.0, 600.0
NLAY = 12
BOTM = [-1.5 * (k + 1) for k in range(10)] + [-22.0, -35.0]
K_OCEAN, K_LAGOON, K_LIME = 60.0, 20.0, 600.0        # m/d
POR_SED, POR_LIME = 0.30, 0.20
R_VEG, R_CLEAR = 1.6e-3, 2.6e-3                      # m/d long-term recharge (vegetated / cleared land)
Q_GALLERY = 16.0                                     # m3/d in total
ATV_OLD = 0.02                                       # m: vertical transverse dispersivity of the 2019 calibration
YEARS, NSTP = 20, 240
DAYS_PER_YEAR = 365.25


def island_polygon(n=72):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    f = 1 + 0.12 * np.sin(2 * th + 0.5) + 0.08 * np.cos(3 * th) + 0.05 * np.sin(5 * th + 1.0)
    return [(round(CX + 650 * f[i] * np.cos(th[i]), 1), round(CY + 220 * f[i] * np.sin(th[i]), 1)) for i in range(n)]


def outer_polygon(n=48):
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return [(round(CX + 1000 * np.cos(t), 1), round(CY + 520 * np.sin(t), 1)) for t in th]


CHANNEL = [(1115.0, 360.0), (1205.0, 360.0), (1235.0, 585.0), (1145.0, 585.0)]      # proposed boat channel (m)
# (the outline was placed so that no cell centre lies within 2 m of it; build() asserts this)


def make_grid(ws):
    isl, out = island_polygon(), outer_polygon()
    tri = Triangle(angle=30, model_ws=str(ws), exe_name=f"{BIN}/triangle")
    tri.add_polygon(out)
    tri.add_polygon(isl)
    tri.add_region((CX, CY), 1, maximum_area=1100.0)           # island
    tri.add_region((CX + 900.0, CY), 0, maximum_area=6500.0)  # reef flat
    tri.build(verbose=False)
    vor = VoronoiGrid(tri)
    return vor.get_disv_gridprops(), Polygon(isl), Polygon(out)


def build():
    tmp = HERE / "_grid_tmp"
    tmp.mkdir(exist_ok=True)
    gp, isl, out = make_grid(tmp)
    shutil.rmtree(tmp, ignore_errors=True)
    ncpl = gp["ncpl"]
    cell2d = gp["cell2d"]
    xc = np.array([c[1] for c in cell2d])
    yc = np.array([c[2] for c in cell2d])
    verts = {v[0]: (v[1], v[2]) for v in gp["vertices"]}
    area = np.array([Polygon([verts[i] for i in c[4:4 + c[3]]]).area for c in cell2d])
    land_poly = isl.buffer(-5.0)                               # cells on the shoreline count as sea
    land = np.array([land_poly.contains(Point(x, y)) for x, y in zip(xc, yc)])
    edge_poly = out.buffer(-25.0)
    edge = np.array([not edge_poly.contains(Point(x, y)) for x, y in zip(xc, yc)])   # outermost ring of cells
    print("cells", ncpl, "land", land.sum(), "sea", (~land).sum(), "edge", edge.sum(), "area", area.min(), area.max())
    assert land.sum() > 200 and (~land).sum() > 100 and edge.sum() > 20 and not (land & edge).any()

    ws = OUT / "model"
    if ws.exists():
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="rakai", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(YEARS * DAYS_PER_YEAR, NSTP, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf_rakai", save_flows=True)
    ims_f = flopy.mf6.ModflowIms(sim, filename="gwf_rakai.ims", print_option="SUMMARY", linear_acceleration="BICGSTAB",
                                 outer_maximum=200, inner_maximum=500, outer_dvclose=1e-8, inner_dvclose=1e-9,
                                 rcloserecord=[1e-6, "strict"])
    sim.register_ims_package(ims_f, ["gwf_rakai"])
    disv_kw = dict(nlay=NLAY, ncpl=ncpl, nvert=gp["nvert"], top=0.0, botm=[np.full(ncpl, b) for b in BOTM],
                   vertices=gp["vertices"], cell2d=cell2d, length_units="meters")
    flopy.mf6.ModflowGwfdisv(gwf, **disv_kw)
    # Holocene sediments (layers 1-10): coarse on the ocean side (north of an oblique line), finer on the lagoon side;
    # Pleistocene limestone (layers 11-12)
    ocean_side = (yc - CY) - 0.12 * (xc - CX) > 0.0
    k_sed = np.where(ocean_side, K_OCEAN, K_LAGOON)
    k = np.array([k_sed] * 10 + [np.full(ncpl, K_LIME)] * 2)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k / 10.0, save_specific_discharge=False)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfbuy(gwf, denseref=1000.0, packagedata=[(0, 25.0, 0.0, "gwt_rakai", "SALINITY")])
    # recharge: vegetated land (west of x = 1150) and cleared land around the village (east of it)
    rate = np.where(xc < 1150.0, R_VEG, R_CLEAR)
    rch = [((0, int(i)), float(rate[i]), 0.0) for i in np.where(land)[0]]
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=rch, auxiliary=["SALINITY"], pname="RCH", maxbound=len(rch))
    # sea: reef-flat cells (layer 1, through the top) and the outermost ring of cells (all layers, through the side)
    ghb = []
    for i in np.where(~land)[0]:
        ghb.append(((0, int(i)), 0.0, round(float(area[i] * (k[0, i] / 10.0) / 0.75), 3), 1.0, 1025.0))
    for i in np.where(edge)[0]:
        for lay in range(1, NLAY):
            thick = (BOTM[lay - 1] - BOTM[lay])
            ghb.append(((lay, int(i)), 0.0, round(float(k[lay, i] * thick * np.sqrt(area[i]) / 40.0), 3), 1.0, 1025.0))
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=ghb, auxiliary=["SALINITY", "DENSITY"], pname="SEA", maxbound=len(ghb))
    # infiltration gallery: the eight land cells nearest to the gallery line (800, 600) - (980, 606), layer 1
    from shapely.geometry import LineString
    line = LineString([(800.0, 600.0), (980.0, 606.0)])
    d = np.array([line.distance(Point(x, y)) for x, y in zip(xc, yc)])
    d[~land] = 1e9
    gal = np.argsort(d)[:8]
    wel = [((0, int(i)), -Q_GALLERY / 8.0) for i in sorted(gal)]
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, pname="GALLERY", maxbound=len(wel))
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf_rakai.hds", budget_filerecord="gwf_rakai.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt_rakai", save_flows=True)
    ims_t = flopy.mf6.ModflowIms(sim, filename="gwt_rakai.ims", print_option="SUMMARY", linear_acceleration="BICGSTAB",
                                 outer_maximum=200, inner_maximum=500, outer_dvclose=1e-7, inner_dvclose=1e-8,
                                 rcloserecord=[1e-7, "strict"], under_relaxation="DBD", under_relaxation_theta=0.7,
                                 under_relaxation_kappa=0.1, under_relaxation_gamma=0.2, under_relaxation_momentum=0.0)
    sim.register_ims_package(ims_t, ["gwt_rakai"])
    flopy.mf6.ModflowGwtdisv(gwt, **disv_kw)
    flopy.mf6.ModflowGwtic(gwt, strt=1.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=5.0, alv=5.0, ath1=0.5, ath2=ATV_OLD, atv=ATV_OLD, diffc=1.0e-4)
    por = np.array([np.full(ncpl, POR_SED)] * 10 + [np.full(ncpl, POR_LIME)] * 2)
    flopy.mf6.ModflowGwtmst(gwt, porosity=por)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("SEA", "AUX", "SALINITY"), ("RCH", "AUX", "SALINITY")])
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt_rakai.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf_rakai", exgmnameb="gwt_rakai", filename="rakai.gwfgwt")
    sim.write_simulation(silent=True)
    for p in ws.glob("*.grb"):
        p.unlink()

    # ---- other input files
    rng = np.random.default_rng(505)
    fac = np.concatenate([np.round(rng.uniform(0.05, 0.55, 24), 2), np.ones(36)])
    fac[:24] = np.round(fac[:24] * (0.30 * 24 / fac[:24].sum()), 2)        # drought months average 0.30
    lines = ["month,recharge_factor"] + [f"{m + 1},{fac[m]:.2f}" for m in range(60)]
    (OUT / "recharge_factor.csv").write_text("\n".join(lines) + "\n")

    def gj(name, coords):
        ring = [list(p) for p in coords] + [list(coords[0])]
        return {"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"name": name},
                "geometry": {"type": "Polygon", "coordinates": [ring]}}]}
    (OUT / "channel.geojson").write_text(json.dumps(gj("proposed boat channel", CHANNEL), indent=1))
    (OUT / "island.geojson").write_text(json.dumps(gj("island shoreline", island_polygon()), indent=1))

    # facts for the notes (not shipped)
    ch = Polygon(CHANNEL)
    inch = np.array([ch.contains(Point(x, y)) for x, y in zip(xc, yc)])
    dist = min(ch.exterior.distance(Point(x, y)) for x, y in zip(xc, yc))
    assert dist > 2.0, f"a cell centre lies {dist:.2f} m from the channel outline: move the outline"
    info = {"ncpl": int(ncpl), "land_cells": int(land.sum()), "sea_cells": int((~land).sum()), "edge_cells": int(edge.sum()),
            "island_area_cells_m2": float(area[land].sum()), "recharge_total_m3d": float((area * rate)[land].sum()),
            "gallery_cells_1based": [int(i) + 1 for i in sorted(gal)], "channel_cells": int(inch.sum()),
            "channel_land_cells": int((inch & land).sum()), "min_distance_centre_to_channel_edge_m": float(dist),
            "channel_cell_area_m2": float(area[inch].sum()), "drought_factor_mean": float(fac[:24].mean())}
    (HERE / "inputs_info.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info))
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs size MB", round(size / 1e6, 2), sorted(p.name for p in ws.iterdir()))


if __name__ == "__main__":
    build()
