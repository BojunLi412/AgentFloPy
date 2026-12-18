"""Read MF6 time-series input (TS, TAS, ATS, SPC/SPCA) and evaluate it exactly as MF6 does.
Tested on MF6 6.8.1 / flopy 3.11.0 (evidence: details.md).

The code lives in skills_v2/tools/mf6_read.py and is re-exported here under these names (in mf6_read:
Series = TsSeries, value_at = ts_value_at, package_options / period_blocks / active_rows = ts_*).

Index: function -> returns
  read_ts(path)                       -> {NAME (upper): Series(times, values, method, sfac, name)}
  read_tas(path, ncpl)                -> Series with values of shape (ntimes, ncpl) (one layer array per time)
  step_value(series, t0, t1)          -> the value MF6 applies over the time step [t0, t1]:
                                         STEPWISE / LINEAR: time AVERAGE over the step; LINEAREND: value at t1;
                                         times sfac. ValueError if [t0, t1] is not covered (MF6 stops too)
  series_integral(series, t0, t1)     -> exact integral of the (continuous) series over [t0, t1], times sfac
                                         (STEPWISE: piecewise constant; LINEAR, LINEAREND: piecewise linear)
  ts_volume(series, t0, t1)           -> alias of series_integral (pumped volume of a rate series, m3)
  package_options(path)               -> {"TS6": [files], "TAS6": [files], "READASARRAYS": bool,
                                          "AUXILIARY": [names], "BOUNDNAMES": bool}
  period_blocks(path)                 -> {kper (1-based): [token rows]}  (MF6 carries a block forward
                                         until the next one; an empty block switches the package off)
  read_ats(path)                      -> {kper (1-based): (dt0, dtmin, dtmax, dtadj, dtfailadj)}
  tdis_info(ws)                       -> dict(perioddata=[(perlen, nstp, tsmult)], ats_file=Path|None,
                                              ats={kper: row}, starts=[t_start of each period])
  ats_log(mfsim_lst)                  -> dict(steps={kper: n}, dts={kper: [dt...]}, retries=int,
                                              retry_lines=[...])
  step_bounds(cbc)                    -> [(kper, kstp, t0, t1)] for every saved step (1-based kper, kstp)
  saved_times(path)                   -> times of every record of a head / concentration file

Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/timeseries-builder"); from tools_timeseries import *
    s = read_ts("ws/wel.ts")["PUMP"]
    v = step_value(s, 2.4, 4.8)            # m3/d that MF6 applies in the step 2.4-4.8 d
    V = series_integral(s, 0, 30)          # m3: compare with budget_term(cbc, "WEL", 0, 30)
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from mf6_read import (TS_METHODS as METHODS, TS_TIME_TOL as TIME_TOL, TsSeries as Series,  # noqa: E402,F401
                      _ATS_RETRY, _ATS_SET, _ts_antideriv as _antideriv, _ts_blocks as _blocks,
                      _ts_covered as _covered, _ts_lines as _lines, _ts_read_array as _read_array, _ts_tok as _tok,
                      ats_log, read_ats, read_tas, read_ts, saved_times, series_integral, step_bounds, step_value,
                      tdis_info, ts_active_rows as active_rows, ts_package_options as package_options,
                      ts_period_blocks as period_blocks, ts_value_at as value_at, ts_volume)
