"""MCA02: independent rebuild from the request text (different code path: concentrations from the binary
concentration file, cells located by hand, default solver closure). Evaluates Phi and the predictions at the
reference parameters; they must reproduce answer.json."""
import json
import subprocess
import tempfile
from pathlib import Path

import flopy
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "MCA02"
MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
ans = json.loads((HERE / "answer.json").read_text())
kf = pd.read_csv(INP / "k_field.csv", header=None).to_numpy()
br = pd.read_csv(INP / "bromide.csv")
rc = lambda x, y: (40 - 1 - int(y), int(x))                      # 1 m cells, row 1 in the north


def run(al, n, tend):
    ws = Path(tempfile.mkdtemp())
    sim = flopy.mf6.MFSimulation(sim_ws=str(ws), exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=2, perioddata=[(2.0, 4, 1.0), (tend - 2.0, int(tend - 2), 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="q")
    a = flopy.mf6.ModflowIms(sim, filename="q.ims", outer_dvclose=1e-8, inner_dvclose=1e-9)
    sim.register_ims_package(a, ["q"])
    flopy.mf6.ModflowGwfdis(gwf, nrow=40, ncol=120, delr=1.0, delc=1.0, top=20.0, botm=14.0)
    flopy.mf6.ModflowGwfic(gwf, strt=25.3)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=kf)
    flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[((0, i, 0), 25.60) for i in range(40)] + [((0, i, 119), 25.00) for i in range(40)])
    gwt = flopy.mf6.ModflowGwt(sim, modelname="b")
    b = flopy.mf6.ModflowIms(sim, filename="b.ims", linear_acceleration="BICGSTAB", outer_maximum=200)
    sim.register_ims_package(b, ["b"])
    flopy.mf6.ModflowGwtdis(gwt, nrow=40, ncol=120, delr=1.0, delc=1.0, top=20.0, botm=14.0)
    flopy.mf6.ModflowGwtic(gwt, strt=0.0)
    flopy.mf6.ModflowGwtadv(gwt, scheme="TVD")
    flopy.mf6.ModflowGwtdsp(gwt, alh=al, ath1=al / 5.0)
    flopy.mf6.ModflowGwtmst(gwt, porosity=n)
    flopy.mf6.ModflowGwtsrc(gwt, stress_period_data={0: [((0, *rc(20.5, 19.5)), 5000.0 / 2.0)], 1: []})
    flopy.mf6.ModflowGwtssm(gwt)
    flopy.mf6.ModflowGwtoc(gwt, concentration_filerecord="b.ucn", saverecord=[("CONCENTRATION", "ALL")])
    flopy.mf6.ModflowGwfgwt(sim, exgtype="GWF6-GWT6", exgmnamea="q", exgmnameb="b")
    sim.write_simulation(silent=True)
    assert "Normal termination" in subprocess.run([MF6], cwd=ws, capture_output=True, text=True).stdout
    u = flopy.utils.HeadFile(ws / "b.ucn", text="CONCENTRATION")
    return np.array(u.get_times()), u.get_alldata()[:, 0]


al, n = ans["alpha_l_m"], ans["porosity"]
t, c = run(al, n, 150.0)
phi = 0.0
for row in br[br.nd == 0].itertuples():
    x = 35.5 if row.well == "MW-1" else 50.5
    i = int(np.argmin(np.abs(t - row.day)))
    assert abs(t[i] - row.day) < 1e-9
    phi += ((row.conc_mg_L - c[i][rc(x, 19.5)]) / row.sd_mg_L) ** 2
t, c = run(al, n, 300.0)
pb = c[:, rc(75.5, 19.5)[0], rc(75.5, 19.5)[1]]
res = {"phi_at_reference_parameters": float(phi), "phi_min_reference": ans["phi_min"],
       "conc_pb1_day200_mg_per_L": float(pb[int(np.argmin(np.abs(t - 200.0)))]), "reference_day200": ans["conc_pb1_day200_mg_per_L"],
       "peak_conc_pb1_mg_per_L": float(pb.max()), "reference_peak": ans["peak_conc_pb1_mg_per_L"]}
(HERE / "independent_check.json").write_text(json.dumps(res, indent=1))
print(json.dumps(res, indent=1))
assert abs(phi / ans["phi_min"] - 1) < 5e-3 and abs(res["conc_pb1_day200_mg_per_L"] / ans["conc_pb1_day200_mg_per_L"] - 1) < 5e-3
assert abs(res["peak_conc_pb1_mg_per_L"] / ans["peak_conc_pb1_mg_per_L"] - 1) < 5e-3
