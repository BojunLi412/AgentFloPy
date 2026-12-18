"""ESP04 reference: confined aquifer response to a linearly ramped river stage (CHD driven by a LINEAR time series)."""
import json, os
import numpy as np
from scipy.special import erfc
import flopy

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
K, BTH, S = 25.0, 20.0, 2.0e-4      # m/d, m, storativity (-)
H0, DH, T_RAMP = 0.0, 2.4, 2.0       # initial level, stage rise (m), ramp duration (d)
X_OBS = 1500.0
LENGTH = 40000.0


def run(ws, dx=25.0, dt=0.01, ss=S / BTH, t_end=5.0):
    ncol = int(LENGTH / dx) + 1
    nper_steps = int(round(t_end / dt))
    sim = flopy.mf6.MFSimulation(sim_name="esp04", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(t_end, nper_steps, 1.0)])
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-11)
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=ncol, delr=dx, delc=1.0, top=20.0, botm=0.0)
    flopy.mf6.ModflowGwfnpf(gwf, k=K, icelltype=0)
    flopy.mf6.ModflowGwfic(gwf, strt=H0)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=ss, transient=True)
    chd = flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), "stage"]])
    chd.ts.initialize(filename="stage.ts", timeseries=[(0.0, H0), (T_RAMP, H0 + DH), (1000.0, H0 + DH)],
                      time_series_namerecord="stage", interpolation_methodrecord="linear")
    iobs = int(round(X_OBS / dx))
    flopy.mf6.ModflowUtlobs(gwf, continuous={"obs.csv": [("ow", "head", (0, 0, iobs))]})
    flopy.mf6.ModflowGwfoc(gwf)
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    o = np.genfromtxt(os.path.join(ws, "obs.csv"), delimiter=",", names=True)
    out = {}
    for t, key in [(1.5, "head_rise_obs_day1p5_m"), (4.0, "head_rise_obs_day4_m")]:
        out[key] = float(np.interp(t, o["time"], o["OW"]) - H0)
    return out


def ramp(x, t, D):
    t = np.asarray(t, float)
    r = np.zeros_like(t)
    m = t > 0
    u = x / np.sqrt(4 * D * t[m])
    r[m] = t[m] * ((1 + 2 * u ** 2) * erfc(u) - 2 * u / np.sqrt(np.pi) * np.exp(-u ** 2))
    return r


def closed_form(t):
    D = K * BTH / S
    return DH / T_RAMP * (ramp(X_OBS, np.array([t]), D) - ramp(X_OBS, np.array([t - T_RAMP]), D))[0]


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "run"))
    json.dump(ans, open(os.path.join(here, "answer.json"), "w"), indent=1)
    print(ans, "closed form", closed_form(1.5), closed_form(4.0))
