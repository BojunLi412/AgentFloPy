"""Evidence: an inflow package missing from SSM brings water at C = 0 (GWT) or T = 0 C (GWE) (audit rule ssm-missing).

Model: 1 layer, 1 row, 50 x 2 m columns, K = 10 m/d, CHD 10 m (left, aux 1.0 / 20 C) and 9 m (right, aux 0 / 10 C),
recharge 0.01 m/d with aux 5.0 (GWT) or 10 C (GWE); n = 0.3; steady flow, 400 d. Reported: C (T) at x = 81 m and
the mass (energy) rate entering with recharge (budget line RCH, package SSM_RCH-1) at the end. MF6 prints no warning:
the omitted package still appears in the transport budget, with 0 entering.
  all        SSM lists CHD-1 and RCH-1
  no_rch     SSM lists CHD-1 only
  none       SSM with an empty SOURCES block
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import flopy

from _common import DEFAULT_EXE, DEFAULT_WORK, fresh, last, rnd, run, save

NCOL, DX = 50, 2.0


def build(ws, exe, kind, sources):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=1, perioddata=[(400.0, 100, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    ims = flopy.mf6.ModflowIms(sim, filename="gwf.ims")
    sim.register_ims_package(ims, ["gwf"])
    dis = dict(nlay=1, nrow=1, ncol=NCOL, delr=DX, delc=1.0, top=10.0, botm=0.0)
    flopy.mf6.ModflowGwfdis(gwf, **dis)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0, save_specific_discharge=True, save_saturation=True)
    flopy.mf6.ModflowGwfic(gwf, strt=10.0)
    cin, cout, crch, c0 = (1.0, 0.0, 5.0, 0.0) if kind == "gwt" else (20.0, 10.0, 10.0, 10.0)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), 10.0, cin], [(0, 0, NCOL - 1), 9.0, cout]],
                            auxiliary=["CX"], pname="CHD-1")
    flopy.mf6.ModflowGwfrch(gwf, stress_period_data=[[(0, 0, j), 0.01, crch] for j in range(NCOL)],
                            auxiliary=["CX"], pname="RCH-1")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", budget_filerecord="gwf.cbc",
                           saverecord=[("HEAD", "LAST"), ("BUDGET", "LAST")])
    src = [(p, "AUX", "CX") for p in sources]
    if kind == "gwt":
        m = flopy.mf6.ModflowGwt(sim, modelname="t")
        ims2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="BICGSTAB")
        sim.register_ims_package(ims2, ["t"])
        flopy.mf6.ModflowGwtdis(m, **dis)
        flopy.mf6.ModflowGwtic(m, strt=c0)
        flopy.mf6.ModflowGwtadv(m, scheme="TVD")
        flopy.mf6.ModflowGwtdsp(m, alh=1.0, ath1=0.1)
        flopy.mf6.ModflowGwtmst(m, porosity=0.3)
        flopy.mf6.ModflowGwtssm(m, sources=src or None)
        flopy.mf6.ModflowGwtoc(m, concentration_filerecord="t.ucn", saverecord=[("CONCENTRATION", "LAST")],
                               printrecord=[("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="gwf", exgmnameb="t")
    else:
        m = flopy.mf6.ModflowGwe(sim, modelname="t")
        ims2 = flopy.mf6.ModflowIms(sim, filename="t.ims", linear_acceleration="BICGSTAB")
        sim.register_ims_package(ims2, ["t"])
        flopy.mf6.ModflowGwedis(m, **dis)
        flopy.mf6.ModflowGweic(m, strt=c0)
        flopy.mf6.ModflowGweadv(m, scheme="TVD")
        flopy.mf6.ModflowGwecnd(m, alh=1.0, ath1=0.1, ktw=0.58 * 86400, kts=2.5 * 86400)
        flopy.mf6.ModflowGweest(m, porosity=0.3, heat_capacity_water=4184.0, density_water=1000.0,
                                heat_capacity_solid=840.0, density_solid=2650.0)
        flopy.mf6.ModflowGwessm(m, sources=src or None)
        flopy.mf6.ModflowGweoc(m, temperature_filerecord="t.ucn", saverecord=[("TEMPERATURE", "LAST")],
                               printrecord=[("BUDGET", "LAST")])
        flopy.mf6.ModflowGwfgwe(sim, exgtype="GWF6-GWE6", exgmnamea="gwf", exgmnameb="t")
    return sim


def rch_in(lst: Path) -> float:
    """Rate of the RCH line (package SSM_RCH-1) in the IN part of the last transport budget table."""
    txt = lst.read_text(errors="replace")
    blk = txt[txt.rfind("BUDGET FOR ENTIRE MODEL"):]
    blk = blk[:blk.find("TOTAL IN")]
    v = re.findall(r"^\s*RCH\s*=\s*[-+0-9.Ee]+\s+RCH\s*=\s*([-+0-9.Ee]+)\s+SSM_RCH-1", blk, re.M)
    return float(v[0]) if v else float("nan")


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    for kind in ("gwt", "gwe"):
        for name, srcs in {"all": ["CHD-1", "RCH-1"], "no_rch": ["CHD-1"], "none": []}.items():
            ws = fresh(a.work / "ssm" / f"{kind}_{name}")
            run(build(ws, a.exe, kind, srcs))
            text = "CONCENTRATION" if kind == "gwt" else "TEMPERATURE"
            c = last(ws, "t", text)[0, 0, :]
            res[f"{kind}_{name}"] = rnd({"value_x81m": float(c[40]), "value_min": float(c.min()),
                                         "rch_in_rate": rch_in(ws / "t.lst")})
            print(kind, name, res[f"{kind}_{name}"])
    save("ssm", res)
    return res


if __name__ == "__main__":
    main()
