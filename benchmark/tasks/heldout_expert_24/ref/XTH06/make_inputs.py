"""Generate inputs of XTH06 (Briar Creek headwater seep, nitrate).

Writes tasks/heldout_expert_24/inputs/XTH06/:
  flow_model/            calibrated steady-state MODFLOW 6 GWF model (sim 'briar', model 'briar'):
                         DIS, NPF (Newton), IC, UZF (infiltration by land use, groundwater seepage to land surface,
                         no ET), GHB (west), RIV (Briar Creek), WEL (dairy lagoon leakage), MAW (supply well PW-1)
  land_use.geojson       land-use polygons (vertices on the 25 m grid lines) and the PW-1 location
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[1] / "inputs" / "XTH06"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"

LX, LY, D = 1500.0, 1000.0, 25.0
NCOL, NROW, NLAY = 60, 40, 3
BOTM = [95.0, 88.0, 78.0]
KH, KV = [10.0, 18.0, 6.0], [1.0, 1.8, 0.6]
LANDUSE = {   # name: (polygon, infiltration m/yr)
    "cropland": ([[0, 0], [800, 0], [800, 1000], [0, 1000], [0, 0]], 0.30),
    "woodland": ([[800, 0], [1250, 0], [1250, 500], [800, 500], [800, 0]], 0.20),
    "pasture": ([[800, 500], [1250, 500], [1250, 1000], [800, 1000], [800, 500]], 0.25),
    "wetland": ([[1250, 0], [1500, 0], [1500, 1000], [1250, 1000], [1250, 0]], 0.20),
}
FARMSTEAD = [[450, 550], [600, 550], [600, 700], [450, 700], [450, 550]]     # dairy farmstead: pasture rates
LAGOON = [[500, 600], [550, 600], [550, 650], [500, 650], [500, 600]]
PW1 = (862.5, 437.5)


def top_elev(d=D):
    ncol, nrow = int(LX / d), int(LY / d)
    x = (np.arange(ncol) + 0.5) * d
    t = np.where(x < 1300.0, 100.4 + 11.6 * ((1300.0 - x) / 1300.0) ** 1.5, 100.0 + 0.002 * (1500.0 - x))
    return np.tile(t, (nrow, 1))


def landuse_grid(d=D):
    from matplotlib.path import Path as MPath
    NCOL, NROW = int(LX / d), int(LY / d)
    xc = (np.arange(NCOL) + 0.5) * d
    yc = LY - (np.arange(NROW) + 0.5) * d
    XC, YC = np.meshgrid(xc, yc)
    pts = np.c_[XC.ravel(), YC.ravel()]
    lu = np.empty(NROW * NCOL, dtype=object)
    for name, (poly, _) in LANDUSE.items():
        lu[MPath(np.array(poly, float)).contains_points(pts)] = name
    lu[MPath(np.array(FARMSTEAD, float)).contains_points(pts)] = "farmstead"
    return lu.reshape(NROW, NCOL)


def build_flow(ws: Path, d: float = D):
    NCOL, NROW = int(LX / d), int(LY / d)
    if ws.exists():
        shutil.rmtree(ws)
    sim = flopy.mf6.MFSimulation(sim_name="briar", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(365.25, 1, 1.0)], time_units="days")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="briar", save_flows=True, newtonoptions="NEWTON")
    flopy.mf6.ModflowIms(sim, filename="briar.ims", complexity="complex", outer_dvclose=1e-6, inner_dvclose=1e-8,
                         outer_maximum=500, linear_acceleration="bicgstab")
    flopy.mf6.ModflowGwfdis(gwf, nlay=NLAY, nrow=NROW, ncol=NCOL, delr=d, delc=d, top=top_elev(d), botm=BOTM,
                            length_units="meters")
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=KH, k33=KV, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=103.0)
    lu = landuse_grid(d)
    rate = {k: v[1] / 365.25 for k, v in LANDUSE.items()}
    rate["farmstead"] = LANDUSE["pasture"][1] / 365.25
    pkd, per = [], []
    n = 0
    for i in range(NROW):
        for j in range(NCOL):
            pkd.append((n, (0, i, j), 1, -1, 0.3, 0.5, 0.05, 0.38, 0.10, 4.0, f"{lu[i, j]}"))
            per.append((n, rate[lu[i, j]], 0.0, 0.0, 0.0, 0.0, 0.0, 0.0))
            n += 1
    flopy.mf6.ModflowGwfuzf(gwf, pname="UZF-1", boundnames=True, simulate_gwseep=True, nuzfcells=n,
                            packagedata=pkd, perioddata={0: per}, ntrailwaves=7, nwavesets=40, save_flows=True)
    ghb = []
    for k in range(NLAY):
        thick = (106.0 - BOTM[0]) if k == 0 else (BOTM[k - 1] - BOTM[k])
        for i in range(NROW):
            ghb.append(((k, i, 0), 106.0, KH[k] * d * thick / 200.0))
    flopy.mf6.ModflowGwfghb(gwf, pname="GHB-1", stress_period_data={0: ghb})
    flopy.mf6.ModflowGwfriv(gwf, pname="RIV-1", stress_period_data={0: [((0, i, NCOL - 1), 99.6, 2.4 * d, 99.0)
                                                                      for i in range(NROW)]})
    from matplotlib.path import Path as MPath
    pl = MPath(np.array(LAGOON, float))
    lag = [(0, i, j) for i in range(NROW) for j in range(NCOL)
           if pl.contains_point(((j + 0.5) * d, LY - (i + 0.5) * d))]
    flopy.mf6.ModflowGwfwel(gwf, pname="LAGOON", stress_period_data={0: [(c, 40.0 / len(lag)) for c in lag]})
    r, c = int((LY - PW1[1]) // d), int(PW1[0] // d)
    conn = [(0, 0, (1, r, c), 95.0, 88.0, 0.0, 0.0), (0, 1, (2, r, c), 88.0, 78.0, 0.0, 0.0)]
    flopy.mf6.ModflowGwfmaw(gwf, pname="PW-1", packagedata=[(0, 0.15, 78.0, 103.0, "THIEM", 2)],
                            connectiondata=conn, perioddata={0: [(0, "RATE", -600.0)]})
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="briar.hds", budget_filerecord="briar.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")], printrecord=[("BUDGET", "LAST")])
    sim.write_simulation(silent=True)
    return sim


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sim = build_flow(OUT / "flow_model")
    feats = [{"type": "Feature", "properties": {"kind": "land_use", "land_use": k},
              "geometry": {"type": "Polygon", "coordinates": [v[0]]}} for k, v in LANDUSE.items()]
    feats.append({"type": "Feature", "properties": {"kind": "land_use", "land_use": "farmstead",
                                                    "note": "dairy farmstead; overrides the polygon it lies in"},
                  "geometry": {"type": "Polygon", "coordinates": [FARMSTEAD]}})
    feats.append({"type": "Feature", "properties": {"kind": "manure_lagoon", "id": "L-1"},
                  "geometry": {"type": "Polygon", "coordinates": [LAGOON]}})
    feats.append({"type": "Feature", "properties": {"kind": "supply_well", "id": "PW-1"},
                  "geometry": {"type": "Point", "coordinates": list(PW1)}})
    gj = {"type": "FeatureCollection", "name": "briar_creek_headwaters",
          "crs": {"type": "name", "properties": {"name": "local grid, metres, origin SW corner of model"}},
          "features": feats}
    (OUT / "land_use.geojson").write_text(json.dumps(gj, indent=1))
    # test-run the flow model in a scratch copy, then remove outputs from the input folder
    tmp = HERE / "ws_flowcheck"
    if tmp.exists():
        shutil.rmtree(tmp)
    shutil.copytree(OUT / "flow_model", tmp)
    import subprocess
    p = subprocess.run([MF6], cwd=tmp, capture_output=True, text=True)
    print(p.stdout[-400:])


if __name__ == "__main__":
    main()
