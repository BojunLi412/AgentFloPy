"""Minimal evidence for the three MF6 behaviours XRD04 depends on (MF6 6.8.1).

A and B use a closed box (two cells, no flow): fracture water starts at 100, no sorption, fast exchange,
run to equilibrium.  Bulk porosities: fracture 0.008, matrix 0.22.

A. CIM (initial matrix concentration) defaults to ZERO, not to the IC of the mobile domain:
   without CIM the 100 in the fractures is diluted into a clean matrix, 100 * 0.008 / 0.228 = 3.51.
B. MST porosity, IST porosity (and bulk density) are per DOMAIN volume, VOLFRAC is a volume fraction:
   converted input (any VOLFRAC) reproduces the bulk storage (3.51); bulk values entered directly do not.
C. A stress stays in force until a later PERIOD block changes it: a well given for period 1 only keeps pumping
   in period 2; an empty PERIOD block for period 2 is needed to switch it off.
"""
import json
import os
import shutil
import tempfile
from pathlib import Path

import flopy

HERE = Path(__file__).resolve().parent
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
TH_F, TH_M = 0.008, 0.22


def _ws():
    d = os.environ.get("RD_TMP")
    return Path(tempfile.mkdtemp(prefix="ev_", dir=d if d and os.path.isdir(d) else None))


def box(mst_poro, ist_poro, volfrac, cim=None):
    ws = _ws()
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(1000.0, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, filename="gwf.ims"), ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=2, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.0)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt")
    sim.register_ims_package(flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB"), ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=2, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwtic(gwt, strt=100.0)
    flopy.mf6.ModflowGwtadv(gwt)
    flopy.mf6.ModflowGwtmst(gwt, porosity=mst_poro)
    kw = dict(porosity=ist_poro, volfrac=volfrac, zetaim=1.0)
    if cim is not None:
        kw["cim"] = cim
    flopy.mf6.ModflowGwtist(gwt, **kw)
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    u = flopy.utils.HeadFile(str(ws / "gwt.ucn"), text="CONCENTRATION")
    c = float(u.get_data()[0, 0, 1])
    u.close()
    shutil.rmtree(ws, ignore_errors=True)
    return c


def persist(empty_block):
    ws = _ws()
    sim = flopy.mf6.MFSimulation(sim_name="ev", sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(1.0, 1, 1.0), (1.0, 1, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    sim.register_ims_package(flopy.mf6.ModflowIms(sim), ["gwf"])
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=3, delr=1.0, delc=1.0, top=1.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=1.0)
    flopy.mf6.ModflowGwfic(gwf, strt=1.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 1.0)])
    spd = {0: [((0, 0, 2), -0.1)]}
    if empty_block:
        spd[1] = []
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data=spd)
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "ALL")])
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    cbc = flopy.utils.CellBudgetFile(str(ws / "gwf.cbc"), precision="double")
    q = [float(r["q"].sum()) for r in cbc.get_data(text="WEL")]
    cbc.close()
    shutil.rmtree(ws, ignore_errors=True)
    return q


if __name__ == "__main__":
    f = 0.992
    res = {
        "expected_equilibrium_from_bulk_porosities": 100.0 * TH_F / (TH_F + TH_M),
        "A_cim_not_given": box(TH_F / (1 - f), TH_M / f, f),
        "A_cim_given_100": box(TH_F / (1 - f), TH_M / f, f, cim=100.0),
        "B_converted_volfrac_0.992": box(TH_F / (1 - f), TH_M / f, f, cim=0.0),
        "B_converted_volfrac_0.5": box(TH_F / 0.5, TH_M / 0.5, 0.5, cim=0.0),
        "B_bulk_values_direct_volfrac_0.992": box(TH_F, TH_M, 0.992, cim=0.0),
        "B_bulk_values_direct_volfrac_0.22": box(TH_F, TH_M, 0.22, cim=0.0),
        "C_well_rate_by_period_no_block_for_period_2": persist(False),
        "C_well_rate_by_period_empty_block_for_period_2": persist(True),
    }
    (HERE / "ist_behaviour.json").write_text(json.dumps(res, indent=1))
    print(json.dumps(res, indent=1))
