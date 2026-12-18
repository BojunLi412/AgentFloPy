"""MFL07 reference: semidiurnal tide propagating into a layered-K coastal confined aquifer.

run(ws, dx=2.5, dt_min=1.0, ncyc=10, ss_trap=False, k_uniform=False, ts_stepwise=False)
The sea-level boundary is a CHD driven by a time series (linear interpolation) sampled every time step.
Amplitude and phase at the wells are obtained by least-squares fitting a sinusoid of the tidal period to
the last 4 cycles of the head record.
"""
import json, os
import flopy
import numpy as np

MF6 = "/opt/agentflopy/envs/flopy/bin/mf6"
L = 3000.0
B = 15.0
K_BEACH, X_BEACH = 80.0, 100.0
K_SAND = 20.0
S = 3.0e-4
A0 = 1.2
TP = 12.42 / 24.0          # tidal period (d)
WELLS = {"w200": 200.0, "w400": 400.0}


def run(ws, dx=2.5, dt_min=1.0, ncyc=10, ss_trap=False, k_uniform=False, ts_stepwise=False):
    n = int(round(L / dx)) + 1
    x = np.arange(n) * dx                         # column 0 centred on the shoreline
    k = np.where(x <= X_BEACH, K_BEACH, K_SAND)
    if k_uniform:
        k[:] = K_SAND
    tend = ncyc * TP
    nstp = int(round(tend / (dt_min / 1440.0)))
    sim = flopy.mf6.MFSimulation(sim_name="mfl07", sim_ws=ws, exe_name=MF6)
    flopy.mf6.ModflowTdis(sim, nper=1, perioddata=[(tend, nstp, 1.0)], time_units="days")
    flopy.mf6.ModflowIms(sim, complexity="simple", outer_dvclose=1e-9, inner_dvclose=1e-10)
    gwf = flopy.mf6.ModflowGwf(sim, modelname="gwf")
    flopy.mf6.ModflowGwfdis(gwf, nlay=1, nrow=1, ncol=n, delr=dx, delc=1.0, top=-5.0, botm=-5.0 - B)
    flopy.mf6.ModflowGwfnpf(gwf, icelltype=0, k=k)
    flopy.mf6.ModflowGwfsto(gwf, iconvert=0, ss=(S if ss_trap else S / B), transient={0: True})
    flopy.mf6.ModflowGwfic(gwf, strt=A0)       # start at high tide (sea level at t = 0)
    tts = np.linspace(0.0, tend, int(round(tend / (2.0 / 1440.0))) + 1)
    ts = [(float(t), float(A0 * np.cos(2 * np.pi * t / TP))) for t in tts]
    chd = flopy.mf6.ModflowGwfchd(gwf, stress_period_data=[[(0, 0, 0), "tide"]])
    chd.ts.initialize(filename="tide.ts", timeseries=ts, time_series_namerecord="tide",
                      interpolation_methodrecord=("stepwise" if ts_stepwise else "linear"))
    # heads at the two wells every step via OBS (wells sit on cell centres for dx dividing 200 m)
    flopy.mf6.ModflowUtlobs(gwf, digits=12, continuous={"heads.csv": [(nm, "HEAD", (0, 0, int(round(xw / dx))))
                                                                     for nm, xw in WELLS.items()]})
    sim.write_simulation(silent=True)
    ok, _ = sim.run_simulation(silent=True)
    assert ok
    rec = np.genfromtxt(os.path.join(ws, "heads.csv"), delimiter=",", names=True)
    times = rec["time"]
    sel = times >= tend - 4 * TP - 1e-9
    t = times[sel]
    w = 2 * np.pi / TP
    G = np.c_[np.ones_like(t), np.cos(w * t), np.sin(w * t)]
    out = {}
    for name, xw in WELLS.items():
        h = rec[name.upper()][sel]
        c, a, b = np.linalg.lstsq(G, h, rcond=None)[0]
        amp = np.hypot(a, b)
        phase = np.arctan2(b, a)                  # h ~ amp*cos(w t - phase); sea phase = 0
        lag_h = (phase % (2 * np.pi)) / w * 24.0
        out[name] = (float(amp), float(lag_h))
    return {"range_w400_m": 2.0 * out["w400"][0], "lag_w400_min": 60.0 * out["w400"][1],
            "_range_w200_m": 2.0 * out["w200"][0], "_lag_w200_min": 60.0 * out["w200"][1]}


if __name__ == "__main__":
    here = os.path.dirname(os.path.abspath(__file__))
    ans = run(os.path.join(here, "ws"))
    print(ans)
    json.dump({k: v for k, v in ans.items() if not k.startswith("_")}, open(os.path.join(here, "answer.json"), "w"), indent=2)
