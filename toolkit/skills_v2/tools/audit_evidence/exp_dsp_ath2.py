"""Evidence: DSP / CND ATH2 defaults to ATH1; ATV acts only on vertical flow (audit rule dsp-ath2).

Model: 2-D vertical section (1 row, 100 x 5 m columns, 20 x 1 m layers), horizontal flow q = 0.1 m/d (n = 0.3),
CNC C = 1 (GWT) / CTP T = 20 C into 10 C water (GWE; CHD inflow at 10 C through SSM, conduction off) in column 2, layers 10-11. 1000 d, TVD.
Reported: C (or T rise) 5 m above the source level at x = 252.5 m (GWE: 52.5 m) and t = 1000 d, and the vertical spread
(second moment, m) of the plume in that column.

Cases (alh = 10, ath1 = 1 unless stated):
  atv_only    atv = 0.1, ath2 unset      -> MF6 uses ath2 = ath1 = 1
  ath2        ath2 = 0.1, atv = 0.1
  ath2_noatv  ath2 = 0.1 (atv unset -> = ath2)
  ath2_atv1   ath2 = 0.1, atv = 1        (atv irrelevant for horizontal flow)
  ath2_set1   ath2 = 1 explicitly        (= atv_only if ath2 defaults to ath1)
  ath1_small  ath1 = 0.01, ath2 = 0.1    (ath1 = y-spreading: irrelevant in a 1-row section)
"""
from __future__ import annotations

import argparse
from pathlib import Path

import flopy
import numpy as np

from _common import DEFAULT_EXE, DEFAULT_WORK, fresh, last, rnd, run, save

NLAY, NCOL, DX, DZ = 20, 100, 5.0, 1.0
CASES = {
    "atv_only": dict(alh=10.0, ath1=1.0, atv=0.1),
    "ath2": dict(alh=10.0, ath1=1.0, ath2=0.1, atv=0.1),
    "ath2_noatv": dict(alh=10.0, ath1=1.0, ath2=0.1),
    "ath2_atv1": dict(alh=10.0, ath1=1.0, ath2=0.1, atv=1.0),
    "ath2_set1": dict(alh=10.0, ath1=1.0, ath2=1.0, atv=0.1),
    "ath1_small": dict(alh=10.0, ath1=0.01, ath2=0.1, atv=0.1),
}


def build(ws: Path, exe: str, disp: dict, kind: str):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(1000.0, 200, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims", outer_dvclose=1e-9, inner_dvclose=1e-10, rcloserecord=1e-8)
    sim.register_ims_package(ims, ["gwf"])
    botm = [20.0 - DZ * (k + 1) for k in range(NLAY)]
    dis = dict(nlay=NLAY, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=20.0, botm=botm)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=25.0)
    hl, hr = 25.0, 25.0 - 0.01 * DX * (NCOL - 1)                     # i = 0.01 -> q = 0.1 m/d
    t0 = 10.0 if kind == "gwe" else 0.0                              # inflow carries the ambient C / T
    chd = [[(k, 0, 0), hl, t0] for k in range(NLAY)] + [[(k, 0, NCOL - 1), hr, t0] for k in range(NLAY)]
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=chd, auxiliary=["AMB"], pname="CHD-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    src = [(9, 0, 2), (10, 0, 2)]
    if kind == "gwt":
        m = flopy.mf6.ModflowGwt(sim, modelname="gwt")
        ims2 = flopy.mf6.ModflowIms(sim, filename="gwt.ims", linear_acceleration="BICGSTAB")
        sim.register_ims_package(ims2, ["gwt"])
        flopy.mf6.ModflowGwtdis(m, **dis)
        flopy.mf6.ModflowGwtic(m, strt=0.0)
        flopy.mf6.ModflowGwtadv(m, scheme="TVD")
        flopy.mf6.ModflowGwtdsp(m, **disp)
        flopy.mf6.ModflowGwtmst(m, porosity=0.3)
        flopy.mf6.ModflowGwtcnc(m, stress_period_data=[[c, 1.0] for c in src])
        flopy.mf6.ModflowGwtssm(m, sources=[("CHD-1", "AUX", "AMB")])
        flopy.mf6.ModflowGwtoc(m, concentration_filerecord="gwt.ucn", saverecord=[("CONCENTRATION", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="gwt")
    else:
        m = flopy.mf6.ModflowGwe(sim, modelname="gwe")
        ims2 = flopy.mf6.ModflowIms(sim, filename="gwe.ims", linear_acceleration="BICGSTAB")
        sim.register_ims_package(ims2, ["gwe"])
        flopy.mf6.ModflowGwedis(m, **dis)
        flopy.mf6.ModflowGweic(m, strt=10.0)
        flopy.mf6.ModflowGweadv(m, scheme="TVD")
        flopy.mf6.ModflowGwecnd(m, ktw=0.6 * 86400 * 0.0, kts=0.0, **disp)       # conduction off: dispersion only
        flopy.mf6.ModflowGweest(m, porosity=0.3, heat_capacity_water=4184.0, density_water=1000.0,
                                heat_capacity_solid=840.0, density_solid=2650.0)
        flopy.mf6.ModflowGwectp(m, stress_period_data=[[c, 20.0] for c in src])
        flopy.mf6.ModflowGwessm(m, sources=[("CHD-1", "AUX", "AMB")])
        flopy.mf6.ModflowGweoc(m, temperature_filerecord="gwe.ucn", saverecord=[("TEMPERATURE", "LAST")])
        flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="gwe")
    return sim


def metrics(ws: Path, kind: str) -> dict:
    if kind == "gwt":
        c = last(ws, "gwt", "CONCENTRATION")[:, 0, :]
    else:
        c = last(ws, "gwe", "TEMPERATURE")[:, 0, :] - 10.0
    j = 50 if kind == "gwt" else 10                          # x = 252.5 m (GWT), 52.5 m (GWE: heat is retarded, R ~ 4.7)
    z = 20.0 - DZ * (np.arange(NLAY) + 0.5)
    w = np.clip(c[:, j], 0, None)
    zc = float((w * z).sum() / w.sum())
    sd = float(np.sqrt((w * (z - zc) ** 2).sum() / w.sum()))
    return {"c_5m_above": float(c[4, j]), "c_centre": float(c[9, j]), "sigma_z_m": sd}


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    for kind in ("gwt", "gwe"):
        for name, disp in CASES.items():
            if kind == "gwe" and name not in ("atv_only", "ath2", "ath2_set1"):
                continue
            ws = fresh(a.work / "dsp_ath2" / f"{kind}_{name}")
            run(build(ws, a.exe, disp, kind))
            res[f"{kind}_{name}"] = rnd(metrics(ws, kind))
            print(kind, name, res[f"{kind}_{name}"])
    save("dsp_ath2", res)
    return res


if __name__ == "__main__":
    main()
