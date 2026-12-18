"""XSU07 inputs: the Wexcombe TCE model (GWF + GWT, complete MF6 simulation as text files), the parameter table,
the candidate measurements and the zone array of layer 2. Writes inputs/XSU07/. Fixed seed.

Settings of the delivered model that matter for the task:
  - loose solver closure in both IMS files (fine for a forward run, not for 2 % finite differences);
  - MST has separate DECAY and DECAY_SORBED arrays (same half-life in both phases);
  - PW-2 is a multi-aquifer well (MAW) with an MWT package: the pumped concentration is the well concentration;
  - concentrations are in mg/L (g/m3).
The hidden data problem is in candidate_measurements.csv: the error of candidate C is 0.04 with the unit label ug/L;
it is the 40 ug/L total sampling error stated in the request (and listed for candidate B), written in mg/L.
"""
from __future__ import annotations

import shutil
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
OUT = Path(__file__).resolve().parents[2] / "inputs" / "XSU07"
NLAY, NROW, NCOL, D = 2, 30, 60, 50.0
YEAR = 365.25
K1, K_MATRIX, K_CHANNEL = 25.0, 12.0, 70.0
POR, RHOB, KD = 0.28, 1700.0, 1.2e-4          # kg/m3, m3/kg
HALF_LIFE_YR = 14.0
ALPHA_L = 12.0
LEAK_CELLS = [(0, 17, 14), (0, 17, 15), (0, 18, 14), (0, 18, 15)]   # 0-based
LEAK_Q, LEAK_C = 0.5, 400.0                    # m3/d per cell, mg/L
PW1 = (1, 8, 37, -700.0)                       # 0-based layer,row,col, m3/d
PW2 = (16, 43, -1100.0)                        # row, col (0-based), m3/d; screened in both layers


def zones():
    """Layer-2 zones: 1 = sand matrix, 2 = palaeochannel (a band about 250 m wide that swings across the model)."""
    z = np.ones((NROW, NCOL), dtype=int)
    for j in range(NCOL):
        centre = 14.5 + 4.0 * np.sin(2 * np.pi * j / 45.0) + 0.04 * j
        for i in range(NROW):
            if abs(i - centre) <= 2.5:
                z[i, j] = 2
    return z


def make_sim(ws):
    z = zones()
    sim = flopy.mf6.MFSimulation(sim_name="wex", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", start_date_time="1996-01-01", nper=2,
                          perioddata=[(20 * YEAR, 80, 1.0), (25 * YEAR, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="wexf", save_flows=True)
    ims_f = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-2, inner_dvclose=1e-2, rcloserecord=[10.0, "STRICT"],
                                 outer_maximum=50, inner_maximum=100, linear_acceleration="BICGSTAB", filename="wexf.ims")
    sim.register_ims_package(ims_f, ["wexf"])
    flopy.mf6.ModflowGwfdis(gwf, length_units="METERS", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=40.0, botm=[28.0, 10.0])
    k2 = np.where(z == 2, K_CHANNEL, K_MATRIX)
    k = np.stack([np.full((NROW, NCOL), K1), k2])
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k, k33=k / 10.0, save_specific_discharge=True)
    flopy.mf6.ModflowGwfic(gwf, strt=36.0)
    chd = [((l, i, 0), 38.0) for l in range(NLAY) for i in range(NROW)] + [((l, i, NCOL - 1), 33.0) for l in range(NLAY) for i in range(NROW)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, pname="CHD")
    flopy.mf6.ModflowGwfrcha(gwf, recharge=4.0e-4, pname="RCH")
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=[(PW1[:3], PW1[3])], boundnames=False, pname="WEL", filename="wexf.wel")
    flopy.mf6.ModflowGwfwel(gwf, auxiliary=["CONCENTRATION"], pname="LEAK", filename="wexf.leak",
                            stress_period_data={0: [(c, LEAK_Q, LEAK_C) for c in LEAK_CELLS], 1: []})
    r, c, q = PW2
    flopy.mf6.ModflowGwfmaw(gwf, nmawwells=1, packagedata=[(0, 0.15, 10.0, 37.0, "THIEM", 2)],
                            connectiondata=[(0, 0, (0, r, c), 40.0, 28.0, 0.0, 0.0), (0, 1, (1, r, c), 28.0, 10.0, 0.0, 0.0)],
                            perioddata={0: [(0, "RATE", q)]}, pname="PW2", filename="wexf.maw", save_flows=True)
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="wexf.hds", budget_filerecord="wexf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])

    gwt = flopy.mf6.ModflowGwt(sim, modelname="wext", save_flows=True)
    ims_t = flopy.mf6.ModflowIms(sim, complexity="SIMPLE", outer_dvclose=1e-3, inner_dvclose=1e-3, rcloserecord=[1.0, "STRICT"],
                                 outer_maximum=50, inner_maximum=100, linear_acceleration="BICGSTAB", filename="wext.ims")
    sim.register_ims_package(ims_t, ["wext"])
    flopy.mf6.ModflowGwtdis(gwt, length_units="METERS", nlay=NLAY, nrow=NROW, ncol=NCOL, delr=D, delc=D, top=40.0, botm=[28.0, 10.0])
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=ALPHA_L, alv=ALPHA_L, ath1=ALPHA_L / 10.0, ath2=ALPHA_L / 100.0, atv=ALPHA_L / 100.0, diffc=0.0)
    lam = np.log(2.0) / (HALF_LIFE_YR * YEAR)
    flopy.mf6.ModflowGwtmst(gwt, porosity=POR, sorption="LINEAR", bulk_density=RHOB, distcoef=KD, first_order_decay=True,
                            decay=lam, decay_sorbed=lam)
    flopy.mf6.ModflowGwtssm(gwt, sources=[("LEAK", "AUX", "CONCENTRATION")])
    flopy.mf6.ModflowGwtmwt(gwt, flow_package_name="PW2", packagedata=[(0, 0.0)], pname="PW2T", filename="wext.mwt")
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="wext.ucn", budget_filerecord="wext.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="wexf", exgmnameb="wext", filename="wex.gwfgwt")
    return sim


if __name__ == "__main__":
    md = OUT / "model"
    if md.exists():
        shutil.rmtree(md)
    md.mkdir(parents=True)
    sim = make_sim(md)
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-20:])
    c = flopy.utils.HeadFile(md / "wext.ucn", text="CONCENTRATION")
    print("times", c.get_times(), "max conc end", c.get_data()[..., :].max())
    for p in list(md.iterdir()):
        if p.suffix in (".hds", ".cbc", ".bud", ".lst", ".grb", ".ucn") or p.name.startswith("."):
            p.unlink()
    np.savetxt(OUT / "zones_layer2.txt", zones(), fmt="%d")
    (OUT / "parameters.csv").write_text(
        "parameter,model_input,sd_log10\n"
        "k_channel,hydraulic conductivity of zone 2 in layer 2 (horizontal and vertical),0.15\n"
        "porosity,porosity (both layers),0.04\n"
        "alpha_L,longitudinal dispersivity (the transverse dispersivities keep their ratios to it),0.20\n"
        "half_life,first-order half-life (dissolved and sorbed phase alike),0.10\n"
        "kd,distribution coefficient,0.20\n"
        "source_conc,TCE concentration of the leak,0.15\n")
    (OUT / "candidate_measurements.csv").write_text(
        "id,measurement,quantity,layer,row,column,date,error_sd,unit\n"
        "A,head in new piezometer PZ-11,head,2,15,30,2026-12-31,0.03,m\n"
        "B,TCE in existing well MW-4,concentration,2,18,31,2026-12-31,40,ug/L\n"
        "C,TCE in new well MW-9,concentration,2,14,43,2026-12-31,0.04,ug/L\n")
    print(sorted(p.name for p in md.iterdir()), sum(p.stat().st_size for p in md.iterdir()) / 1e6, "MB")
    z = zones()
    print("\n".join("".join(str(v) for v in row) for row in z))
