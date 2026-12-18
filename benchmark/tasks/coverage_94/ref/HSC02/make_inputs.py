"""HSC02: writes the provided model (inputs/HSC02/model/) and pit_stages.geojson.

The provided model is the water utility's forecast model without the pit: 3 layers (upper gravel, silt, lower gravel),
40 x 50 cells of 50 m, metres and SECONDS, 12 half-year stress periods from 1 Nov 2024 to 31 Oct 2030, seasonal
recharge arrays in a time-array series (RCHA + TAS).
Planted on purpose:
 - existing_model_setting: the STO package holds only "STEADY-STATE" in period 1, so every period is steady
   (a sequence of seasonal steady states). The request needs a transient run.
 - data_issue: the stage-2 polygon of pit_stages.geojson is written as [northing, easting]; stage 1 is [easting, northing].
"""
import json, shutil
from datetime import date
from pathlib import Path
import numpy as np
import flopy

HERE = Path(__file__).resolve().parent
OUT = HERE.parent.parent / "inputs" / "HSC02"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
XO, YO = 612400.0, 5348200.0
NLAY, NROW, NCOL, D = 3, 40, 50, 50.0
STARTS = [date(2024 + (i + 1) // 2, 11 if i % 2 == 0 else 5, 1) for i in range(13)]   # 1 Nov 2024, 1 May 2025, ...
STAGE1 = [(655.0, 905.0), (948.0, 905.0), (948.0, 1195.0), (790.0, 1245.0), (655.0, 1195.0)]
STAGE2 = [(948.0, 905.0), (1202.0, 905.0), (1202.0, 1140.0), (1105.0, 1195.0), (948.0, 1195.0)]
WINTER, SUMMER = 1.3e-8, 2.5e-9      # recharge, m/s


def smooth_field(rng, sigma_cells):
    from scipy.ndimage import gaussian_filter
    f = gaussian_filter(rng.standard_normal((NROW, NCOL)), sigma_cells, mode="reflect")
    return (f - f.mean()) / f.std()


def write_model(ws, refine=1):
    """refine=1 is the provided model. refine=2 (verification only) splits every cell into 2 x 2 cells with the same
    properties, the same boundary totals and the same well footprint."""
    f = refine
    rep = lambda a: np.repeat(np.repeat(a, f, axis=-2), f, axis=-1)
    nrow, ncol, d = NROW * f, NCOL * f, D / f
    assert STARTS[0] == date(2024, 11, 1) and STARTS[-1] == date(2030, 11, 1)
    perlen = [(STARTS[i + 1] - STARTS[i]).days * 86400.0 for i in range(12)]
    assert sum(perlen) == (date(2030, 11, 1) - date(2024, 11, 1)).days * 86400.0
    ws = Path(ws)
    if ws.exists():
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    rng = np.random.default_rng(20241101)
    k1 = 1.5e-3 * np.exp(0.40 * smooth_field(rng, 4.0))
    k3 = 8.0e-4 * np.exp(0.30 * smooth_field(rng, 5.0))
    k = rep(np.stack([k1, np.full((NROW, NCOL), 1.0e-6), k3]))
    k33 = rep(np.stack([k1 / 10.0, np.full((NROW, NCOL), 1.0e-7), k3 / 10.0]))
    sim = flopy.mf6.MFSimulation(sim_name="kieswerk", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="seconds", start_date_time="2024-11-01T00:00:00", nper=12,
                          perioddata=[(p, 6, 1.0) for p in perlen])
    flopy.mf6.ModflowIms(sim, print_option="summary", complexity="moderate", outer_dvclose=1e-6, outer_maximum=200,
                         inner_maximum=300, inner_dvclose=1e-7, rcloserecord=[1e-7, "strict"], linear_acceleration="bicgstab")
    gwf = flopy.mf6.ModflowGwf(sim, modelname="kw", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, length_units="meters", nlay=NLAY, nrow=nrow, ncol=ncol, delr=d, delc=d, top=430.0,
                            botm=[418.0, 415.0, 400.0], xorigin=XO, yorigin=YO)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=[1, 0, 0], k=k, k33=k33, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=426.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=[1, 0, 0], ss=1.0e-5, sy=[0.20, 0.05, 0.15], steady_state={0: True})
    chd = [[(lay, i, 0), 428.0] for lay in (0, 2) for i in range(nrow)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="chd_west")
    riv = []
    for i in range(nrow):
        stage = 424.6 - 0.6 * (i // f) / (NROW - 1)
        riv.append([(0, i, ncol - 1), round(stage, 4), 0.015 / f, round(stage - 1.5, 4)])
    assert abs(sum(r[2] for r in riv) - 40 * 0.015) < 1e-12
    flopy.mf6.ModflowGwfriv(gwf, stress_period_data=riv, pname="river")
    wel = [[(2, r * f + a, 35 * f + b), -0.025 / f**2, nm] for nm, r in (("W1", 15), ("W2", 25)) for a in range(f) for b in range(f)]
    assert abs(sum(w[1] for w in wel) + 0.05) < 1e-12
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=wel, boundnames=True, pname="wells")
    zone = rep(np.where(np.arange(NCOL)[None, :] < 30, 1.0, 0.5) * np.ones((NROW, 1)))
    t = np.cumsum([0.0] + perlen)
    tas = {float(t[i]): (WINTER if i % 2 == 0 else SUMMER) * zone for i in range(12)}
    tas[float(t[12])] = WINTER * zone
    rch = flopy.mf6.ModflowGwfrcha(gwf, recharge="TIMEARRAYSERIES rch_seasonal", pname="rch")
    rch.tas.initialize(filename="kw.rch.tas", tas_array=tas, time_series_namerecord="rch_seasonal",
                       interpolation_methodrecord="stepwise")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="kw.hds", budget_filerecord="kw.cbc",
                           saverecord=[("HEAD", "ALL"), ("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    for p in list(ws.glob("*.hds")) + list(ws.glob("*.cbc")) + list(ws.glob("*.grb")) + list(ws.glob("*.lst")):
        p.unlink()


def main():
    write_model(OUT / "model")
    # pit polygons in map coordinates; stage 2 with swapped axis order (planted data problem)
    def feat(name, opened, poly, swap):
        ring = [(XO + x, YO + y) for x, y in poly] + [(XO + poly[0][0], YO + poly[0][1])]
        ring = [[b, a] if swap else [a, b] for a, b in ring]
        return {"type": "Feature", "properties": {"stage": name, "opened": opened}, "geometry": {"type": "Polygon", "coordinates": [ring]}}
    gj = {"type": "FeatureCollection", "name": "pit_stages",
          "features": [feat("stage 1", "2026-05-01", STAGE1, False), feat("stage 2", "2028-08-01", STAGE2, True)]}
    (OUT / "pit_stages.geojson").write_text(json.dumps(gj, indent=1))
    size = sum(p.stat().st_size for p in OUT.rglob("*") if p.is_file())
    print("inputs written,", round(size / 1e6, 2), "MB")


if __name__ == "__main__":
    main()
