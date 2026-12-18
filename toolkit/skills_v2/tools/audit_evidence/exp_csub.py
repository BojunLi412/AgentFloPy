"""Evidence: CSUB pcs0 sign under HEAD_BASED, and STO ss with CSUB (audit rules csub-pcs0, csub-sto-ss).

Model: 1 confined cell 100 x 100 m, top 0, bottom -50 m, K 10 m/d; STO iconvert 0, ss 0; CSUB cg_ske_cr 1e-5,
cg_theta 0.3, one no-delay interbed (20 m thick, ssv 1e-3, sse 1e-5 1/m, theta 0.45); period 1 steady,
a GHB (0 m, 0.01 m2/d) fixes the steady head; period 2 (200 d, 40 steps) pumps -20 m3/d. Reported: head at the end (m) and total compaction (m; in this closed cell it is fixed by the pumped volume).
  hb_pcs0_pos   HEAD_BASED, pcs0 = +5   (meant: preconsolidation head 5 m below the initial head)
  hb_pcs0_zero  HEAD_BASED, pcs0 =  0
  hb_pcs0_neg   HEAD_BASED, pcs0 = -5
  sto_ss        HEAD_BASED, pcs0 = -5, STO ss = 1e-5 (CSUB present): a loud MF6 error, so no audit rule
"""
from __future__ import annotations

import argparse
from pathlib import Path

import flopy

from _common import DEFAULT_EXE, DEFAULT_WORK, error_text, fresh, rnd, run, save


def build(ws, exe, head_based, pcs0, ss=0.0):
    sim = flopy.mf6.MFSimulation(sim_name="sim", sim_ws=str(ws), exe_name=exe)
    flopy.mf6.ModflowTdis(sim, time_units="DAYS", nper=2, perioddata=[(1.0, 1, 1.0), (200.0, 40, 1.0)])
    flopy.mf6.ModflowIms(sim, complexity="MODERATE", outer_dvclose=1e-8, inner_dvclose=1e-9)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf", save_flows=True)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=1, delr=100.0, delc=100.0, top=0.0, botm=-50.0)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=10.0)
    flopy.mf6.ModflowGwfic(gwf, strt=0.0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=ss, sy=0.0, steady_state={0: True}, transient={1: True})
    flopy.mf6.ModflowGwfghb(gwf, stress_period_data=[[(0, 0, 0), 0.0, 0.01]])   # fixes the steady head at 0
    flopy.mf6.ModflowGwfwel(gwf, stress_period_data={1: [[(0, 0, 0), -20.0]]})
    pk = [(0, (0, 0, 0), "nodelay", pcs0, 20.0, 1.0, 1e-3, 1e-5, 0.45, 999.0, 0.0)]
    flopy.mf6.ModflowGwfcsub(gwf, ninterbeds=1, packagedata=pk, cg_ske_cr=1e-5, cg_theta=0.3,
                             head_based=head_based, compaction_filerecord="gwf.cmp")
    flopy.mf6.ModflowGwfoc(gwf, head_filerecord="gwf.hds", saverecord=[("HEAD", "ALL")])
    return sim


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", default=DEFAULT_EXE)
    ap.add_argument("--work", type=Path, default=DEFAULT_WORK)
    a = ap.parse_args(argv)
    res = {}
    cases = {"hb_pcs0_pos": (True, 5.0, 0.0), "hb_pcs0_zero": (True, 0.0, 0.0), "hb_pcs0_neg": (True, -5.0, 0.0),
             "sto_ss": (True, -5.0, 1e-5)}
    for name, (hb, p, ss) in cases.items():
        ws = fresh(a.work / "csub" / name)
        ok, buff = run(build(ws, a.exe, hb, p, ss), expect_ok=False)
        if ok:
            cmp_ = flopy.utils.HeadFile(str(ws / "gwf.cmp"), text="CSUB-COMPACTION", precision="double")
            h = flopy.utils.HeadFile(str(ws / "gwf.hds")).get_data()
            res[name] = rnd({"compaction_m": float(cmp_.get_data().ravel()[0]), "head_end": float(h.ravel()[0])},
                            8)
        else:
            res[name] = {"mf6": "ERROR", "message": error_text(ws, buff)}
        print(name, res[name])
    save("csub", res)
    return res


if __name__ == "__main__":
    main()
