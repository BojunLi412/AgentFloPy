"""Minimal MF6 evidence for the SSM behaviours used by XTH02 traps T1, T2 (and T4).

1-row model, 20 cells: inflow CHD (100 mg/L) at the west end, outflow CHD at the east end, EVT in between.
Cases:
  evt_unlisted   EVT not in SSM                   -> ET outflow carries the cell concentration (no evapoconcentration)
  evt_aux        EVT in SSM as AUX, CONC = 0       -> identical to unlisted: AUX is used for inflows only
  evt_auxmixed   EVT in SSM as AUXMIXED, CONC = 0  -> outflow at min(0, C) = 0: water leaves, salt stays
  chd_unlisted   inflow CHD not in SSM             -> inflow enters at 0 mg/L with no warning
It also prints the record names of the GWT binary budget: all SSM packages share ONE ' SOURCE-SINK MIX'
record (entries identified only by node and entry number), while the list file splits SSM_<package> rows.
Source: src/Model/TransportModel/tsp-ssm.f90 (ssm_term, get_ssm_conc, ssm_ot_flow).
"""
import os
import sys

import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"


def run(case, ws):
    sim = flopy.mf6.MFSimulation(sim_name="e", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(3650.0, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-8, inner_dvclose=1e-9)
    nc = 20
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=nc, delr=10., delc=10., top=10., botm=0.)
    flopy.mf6.ModflowGwfnpf(gwf, k=10.0, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=9.5)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, 0, 0), 9.8, 100.0), ((0, 0, nc - 1), 9.0, 0.0)],
                            auxiliary=["CONC"], pname="CHD-1")
    flopy.mf6.ModflowGwfevt(gwf, stress_period_data=[((0, 0, j), 10.0, 0.002, 2.0, 0.0) for j in range(1, nc - 1)],
                            auxiliary=["CONC"], pname="EVT-1")
    flopy.mf6.ModflowGwfoc(gwf, budget_filerecord="gwf.cbc", saverecord=[("BUDGET", "LAST")])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="gwt", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="bicgstab", outer_dvclose=1e-8,
                               inner_dvclose=1e-9)
    sim.register_ims_package(ims, ["gwt"])
    flopy.mf6.ModflowGwtdis(gwt, nlay=1, nrow=1, ncol=nc, delr=10., delc=10., top=10., botm=0.)
    flopy.mf6.ModflowGwtmst(gwt, porosity=0.3)
    flopy.mf6.ModflowGwtadv(gwt, scheme="upstream")
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    src = [("CHD-1", "AUX", "CONC")]
    if case == "evt_aux":
        src.append(("EVT-1", "AUX", "CONC"))
    elif case == "evt_auxmixed":
        src.append(("EVT-1", "AUXMIXED", "CONC"))
    elif case == "chd_unlisted":
        src = [("EVT-1", "AUXMIXED", "CONC")]
    flopy.mf6.ModflowGwtssm(gwt, sources=src)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="gwt.ucn", budget_filerecord="gwt.cbc",
                           saverecord=[("CONCENTRATION", "LAST"), ("BUDGET", "LAST")],
                           printrecord=[("BUDGET", "LAST")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok, case
    c = gwt.output.concentration().get_data()[0, 0, :]
    names = [n.decode().strip() for n in gwt.output.budget().get_unique_record_names()]
    lst = open(os.path.join(ws, "gwt.lst")).read()
    ssm_rows = sorted({tok for ln in lst.splitlines() for tok in ln.split() if tok.startswith("SSM_")})
    return c, names, ssm_rows


if __name__ == "__main__":
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "ws_evidence_ssm")
    for case in ["evt_unlisted", "evt_aux", "evt_auxmixed", "chd_unlisted"]:
        c, names, rows = run(case, os.path.join(base, case))
        print(f"{case:13s} C(cells 2,6,11,19) = {c[1]:8.2f} {c[5]:8.2f} {c[10]:8.2f} {c[18]:8.2f}")
    print("GWT binary budget records:", names)
    print("GWT list-file SSM rows   :", rows)
