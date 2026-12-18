"""XSU07 reference: worth of three candidate measurements for the predicted TCE concentration of well PW-2 at the
end of 2040 (Wexcombe model), by first-order second-moment analysis with finite-difference sensitivities.

Run:  PYTHONNOUSERSITE=1 /opt/agentflopy/envs/flopy/bin/python model.py
The delivered model (inputs/XSU07/model) is loaded with flopy, edited and run in a temporary folder.
Model units: metres, days, mg/L. Reported concentrations are in ug/L.
"""
from __future__ import annotations

import csv
import json
import shutil
import tempfile
import time
from pathlib import Path

import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
HERE = Path(__file__).resolve().parent
INP = HERE.parents[1] / "inputs" / "XSU07"
YEAR = 365.25
T_MEAS = 31.0 * YEAR          # 31 Dec 2026 = end of year 31 after 1 Jan 1996
T_PRED = 45.0 * YEAR          # 31 Dec 2040
FACTOR = 1.02
PARS = ["k_channel", "porosity", "alpha_L", "half_life", "kd", "source_conc"]


def read_tables(correct_issue: bool = True):
    with open(INP / "parameters.csv") as f:
        sd = {r["parameter"]: float(r["sd_log10"]) for r in csv.DictReader(f)}
    assert list(sd) == PARS
    with open(INP / "candidate_measurements.csv") as f:
        cand = list(csv.DictReader(f))
    out = []
    for r in cand:
        e = float(r["error_sd"])
        if r["quantity"] == "concentration":
            assert r["unit"] == "ug/L"
            # candidate C says 0.04 ug/L: the 40 ug/L sampling error of the request written in mg/L (hidden data problem)
            if correct_issue and e < 1.0:
                e = e * 1000.0
        else:
            assert r["unit"] == "m"
        out.append(dict(id=r["id"], quantity=r["quantity"], cell=(int(r["layer"]) - 1, int(r["row"]) - 1, int(r["column"]) - 1),
                        sd=e))
    return sd, out


def simulate(mult: dict | None = None, *, closure: str = "tight", decay_mode: str = "both", dsp_mode: str = "all",
             k_mode: str = "both", nstp_mult: int = 1, keep: str | None = None) -> dict:
    """One run. mult: {parameter: multiplier}. Returns model outputs in model units (m, mg/L)."""
    mult = mult or {}
    ws = Path(keep) if keep else Path(tempfile.mkdtemp(prefix="xsu07_"))
    sim = flopy.mf6.MFSimulation.load(sim_ws=str(INP / "model"), exe_name=MF6, verbosity_level=0)
    sim.set_sim_path(str(ws))
    gwf, gwt = sim.get_model("wexf"), sim.get_model("wext")
    if nstp_mult != 1:
        pd_ = sim.tdis.perioddata.get_data()
        sim.tdis.perioddata = [(float(p[0]), int(p[1]) * nstp_mult, 1.0) for p in pd_]
    if closure == "tight":
        for name, hc, rc in (("wexf", 1e-9, 1e-7), ("wext", 1e-11, 1e-9)):
            ims = sim.get_solution_package(name) if hasattr(sim, "get_solution_package") else None
            ims = ims or sim.get_package(f"{name}.ims")
            ims.outer_dvclose = hc
            ims.inner_dvclose = hc * 0.1
            ims.rcloserecord = [rc, "STRICT"]
            ims.outer_maximum = 300
            ims.inner_maximum = 500
    zones = np.loadtxt(INP / "zones_layer2.txt", dtype=int)
    f = mult.get("k_channel", 1.0)
    if f != 1.0:
        k = gwf.npf.k.array.copy()
        k33 = gwf.npf.k33.array.copy()
        assert np.allclose(k[1][zones == 2], k[1][zones == 2][0]) and (zones == 2).sum() > 100
        k[1][zones == 2] *= f
        gwf.npf.k = k
        if k_mode == "both":
            k33[1][zones == 2] *= f
            gwf.npf.k33 = k33
    f = mult.get("porosity", 1.0)
    if f != 1.0:
        gwt.mst.porosity = gwt.mst.porosity.array * f
    f = mult.get("alpha_L", 1.0)
    if f != 1.0:
        names = ("alh", "alv", "ath1", "ath2", "atv") if dsp_mode == "all" else ("alh",)
        for nm in names:
            setattr(gwt.dsp, nm, getattr(gwt.dsp, nm).array * f)
    f = mult.get("half_life", 1.0)
    if f != 1.0 and decay_mode == "rate_multiplied":   # trap: the rate, not the half-life, multiplied by the factor
        gwt.mst.decay = gwt.mst.decay.array * f
        gwt.mst.decay_sorbed = gwt.mst.decay_sorbed.array * f
    elif f != 1.0:    # a longer half-life is a smaller rate, in both phases
        gwt.mst.decay = gwt.mst.decay.array / f
        if decay_mode == "both":
            gwt.mst.decay_sorbed = gwt.mst.decay_sorbed.array / f
    f = mult.get("kd", 1.0)
    if f != 1.0:
        gwt.mst.distcoef = gwt.mst.distcoef.array * f
    f = mult.get("source_conc", 1.0)
    if f != 1.0:
        leak = gwf.get_package("LEAK")
        spd = leak.stress_period_data.get_data(0)
        spd["concentration"] = spd["concentration"] * f
        leak.stress_period_data = {0: spd, 1: []}
    _, cand = read_tables()
    hcell = [c for c in cand if c["quantity"] == "head"][0]["cell"]
    ccells = {c["id"]: c["cell"] for c in cand if c["quantity"] == "concentration"}
    r_pw2 = gwf.get_package("PW2").connectiondata.get_data()
    pw2_cells = [tuple(x["cellid"]) for x in r_pw2]
    gwf.obs.initialize(filename="wexf.obs", digits=14, continuous={"head.csv": [("ha", "HEAD", hcell)]}) if hasattr(gwf, "obs") and gwf.obs is not None else flopy.mf6.ModflowUtlobs(gwf, digits=14, continuous={"head.csv": [("ha", "HEAD", hcell)]})
    flopy.mf6.ModflowUtlobs(gwt, digits=14, filename="wext.obs",
                            continuous={"conc.csv": [(f"c{k}", "CONCENTRATION", v) for k, v in ccells.items()]
                                        + [(f"cpw2_l{i + 1}", "CONCENTRATION", c) for i, c in enumerate(pw2_cells)]})
    gwt.get_package("PW2T").obs.initialize(filename="wext.mwt.obs", digits=14,
                                           continuous={"pw2.csv": [("cwell", "concentration", (0,))]})
    sim.write_simulation(silent=True)
    ok, buf = sim.run_simulation(silent=True, report=True)
    assert ok, "\n".join(buf[-20:])
    h = np.genfromtxt(ws / "head.csv", delimiter=",", names=True)
    c = np.genfromtxt(ws / "conc.csv", delimiter=",", names=True)
    w = np.genfromtxt(ws / "pw2.csv", delimiter=",", names=True)
    im = int(np.argmin(np.abs(c["time"] - T_MEAS)))
    assert abs(c["time"][im] - T_MEAS) < 1e-6 and abs(c["time"][-1] - T_PRED) < 1e-6
    out = dict(y=float(w["CWELL"].max()), A=float(h["HA"][-1]), B=float(c["CB"][im]), C=float(c["CC"][im]),
               pw2_l1=float(c["CPW2_L1"].max()), pw2_l2=float(c["CPW2_L2"].max()), y_end=float(w["CWELL"][-1]),
               t_peak_yr=float(w["time"][int(np.argmax(w["CWELL"]))] / YEAR), y_series=[float(v) for v in w["CWELL"]])
    ip1 = int(np.argmin(np.abs(c["time"] - 20.0 * YEAR)))          # end of stress period 1: the only earlier saved output
    out.update(A_alt=out["A"], B_alt=float(c["CB"][ip1]), C_alt=float(c["CC"][ip1]))
    if not keep:
        shutil.rmtree(ws, ignore_errors=True)
    return out


def jacobian(factor: float = FACTOR, **kw):
    base = simulate(**kw)
    J = {}
    for p in PARS:
        r = simulate({p: factor}, **kw)
        J[p] = {k: (r[k] - base[k]) / np.log10(factor) for k in ("y", "A", "B", "C", "pw2_l1", "pw2_l2", "y_end", "A_alt", "B_alt", "C_alt")}
    return base, J


def fosm(base, J, sd, cand, ykey: str = "y", conc_to_ugl: float = 1000.0, use_noise: bool = True,
         noise_in_model_units: bool = False, ln_scale: bool = False, obs_suffix: str = "") -> dict:
    """Prior and posterior standard deviation of the prediction (ug/L). Covariance of log10 parameters is diagonal."""
    C = np.diag([sd[p] ** 2 for p in PARS])
    lnf = 1.0 / np.log(10.0) if ln_scale else 1.0                          # trap: sensitivities per natural-log unit
    s = np.array([J[p][ykey] for p in PARS]) * conc_to_ugl * lnf           # ug/L per log10 cycle
    prior_var = float(s @ C @ s)
    out = {"peak_pw2_ugL": base[ykey] * conc_to_ugl, "sd_prior_ugL": float(np.sqrt(prior_var)),
           "s_peak_porosity_ugL": float(s[1]), "s_peak_halflife_ugL": float(s[3])}
    for cnd in cand:
        scale = 1.0 if cnd["quantity"] == "head" else conc_to_ugl          # observation in m or ug/L
        j = np.array([J[p][cnd["id"] + obs_suffix] for p in PARS]) * scale * lnf
        if noise_in_model_units and cnd["quantity"] != "head":
            j = j / conc_to_ugl                                            # trap: observation left in mg/L, error in ug/L
        r = cnd["sd"] ** 2 if use_noise else 0.0
        post = prior_var - float(s @ C @ j) ** 2 / (float(j @ C @ j) + r)
        out[f"sd_post_{cnd['id']}_ugL"] = float(np.sqrt(max(post, 0.0)))
    return out


if __name__ == "__main__":
    t0 = time.time()
    sd, cand = read_tables()
    base, J = jacobian()
    ans = fosm(base, J, sd, cand)
    (HERE / "answer.json").write_text(json.dumps(ans, indent=1))
    (HERE / "jacobian.json").write_text(json.dumps({"base": {k: v for k, v in base.items() if k != "y_series"}, "J": J}, indent=1))
    print(json.dumps(ans, indent=1))
    print("base", {k: round(v, 5) for k, v in base.items() if k != "y_series"})
    for p in PARS:
        print(p, {k: round(v, 5) for k, v in J[p].items()})
    print("y series (ug/L) every 2 yr", np.round(np.array(base["y_series"][7::8]) * 1000, 1))
    print("runtime_s", round(time.time() - t0, 1))
