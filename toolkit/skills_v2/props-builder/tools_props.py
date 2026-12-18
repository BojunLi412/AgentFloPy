"""Readers for time-varying properties (TVK, TVS), array/grid stress packages (RCHA, EVTA, CHDG, WELG,
RIVG, GHBG, DRNG) and OBS output of a MODFLOW 6 GWF model on a DIS grid. Tested on MF6 6.8.1 /
flopy 3.11.0 by skills_v2/props-builder/scripts/selftest.py. The code lives in skills_v2/tools/mf6_read.py
(props_in_effect, grid_cells, obs_vs_output; parsers prefixed pp_ / _pp_ there) and is re-exported here
under the names below.

Everything is read from the MF6 INPUT FILES (name file, package OPTIONS ... FILEIN, PERIOD blocks with
MF6's persistence rules), so a copied template needs no arguments beyond the workspace.

  props_in_effect(ws, kper, model=None) -> dict of (nlay, nrow, ncol) arrays in effect in stress
        period kper (0-based): k, k22, k33 (NPF + TVK, persisting), ss, sy (STO + TVS, persisting, and
        only from periods where STO has its own PERIOD block: details.md P3), icelltype, iconvert,
        and flags "tvs_applied" (False if TVS has a block in kper that MF6 6.8.1 ignores).
  grid_cells(ws, package, kper, model=None) -> {"cells": [(l, r, c), ...] 0-based, "values": {name: array
        of the boundary cells}, "decider": the array that decides (the first one, head/q/stage/bhead/elev,
        unless it is all 3.0e30), "partial": cells with some arrays at 3.0e30 and others set (P12)}
        for a CHDG/WELG/RIVG/GHBG/DRNG package (pname or file name).
  obs_vs_output(ws, model=None) -> one dict per observation: name, type, csv, ids, n (times compared),
        max_err (abs), scale, n_3e30 / n_rows (rows where MF6 wrote 3.0e30: no boundary at that cell in
        that period, P21; those rows are not compared),
        digits; compared with the head file (head; drawdown = strt - h, P17), FLOW-JA-FACE (flow-ja-face,
        + = INTO the first cell, P18) and the package budget records (chd/wel/riv/ghb/drn/rch/evt,
        + = into the aquifer).
  read_array(lines, i, shape, ws) / blocks(path) / model_files(ws) : the MF6 text-input parsers used above.

Budget record names: RCHA writes "RCHA", EVTA "EVTA" (cbc and .lst); CHDG/WELG/... keep "CHD", "WEL", ...
(details.md P25). Usage:
    import sys; sys.path.insert(0, "<repo>/skills_v2/props-builder"); from tools_props import *
    p = props_in_effect("ws", kper=1); k_zone = p["k"][0, 5, 10]
    rows = obs_vs_output("ws"); worst = max(r["max_err"] for r in rows)
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools"))
from mf6_read import (PP_EVT_ARRAYS as EVT_ARRAYS, PP_GRID_ARRAYS as GRID_ARRAYS,  # noqa: E402,F401
                      PP_OBS_PKG_TYPES as OBS_PKG_TYPES, PP_RCH_ARRAYS as RCH_ARRAYS, PP_TWO_D as TWO_D,
                      _pp_cell_top as _cell_top, _pp_cellid as _cellid, _pp_common as _common,
                      _pp_find_pkg as _find_pkg, _pp_griddata as _griddata, _pp_in_scope as _in_scope,
                      _pp_lines as _lines, _pp_named_arrays as _named_arrays, _pp_nper as _nper,
                      _pp_period_lists as _period_lists, _pp_persist as _persist, _pp_pkg_series as _pkg_series,
                      _pp_settings as _settings, _pp_strip as _strip, pp_array_period_data as array_period_data,
                      pp_blocks as blocks, pp_filein as filein, pp_grid_info as grid_info,
                      pp_model_files as model_files, pp_options as options, pp_read_array as read_array, DNODATA,
                      grid_cells, grid_decider, obs_definitions, obs_vs_output, props_in_effect, tvk_tvs_inputs,
                      tvs_intended)

__all__ = ["props_in_effect", "grid_cells", "obs_vs_output", "read_array", "blocks", "model_files",
           "grid_info", "array_period_data", "obs_definitions", "grid_decider", "DNODATA"]
