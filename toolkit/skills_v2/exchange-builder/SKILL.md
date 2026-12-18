---
name: exchange-builder
description: Build, run and check MODFLOW 6 simulations with several models joined by exchanges in FloPy — GWF-GWF, GWT-GWT and GWE-GWE: a domain split into parts, locally refined child grids (LGR, flopy Lgr) around wells, flopy Mf6Splitter, XT3D or GNC on the exchange, transport/heat across a model interface, reading results across models. Use when the user asks for LGR, a parent/child or nested model, several connected models, a split model or an exchange; plain local refinement in one model belongs to disv-builder or disu-builder.
---

# Exchange builder

Start from `reference/exchange_template.py` (MF6 6.8.1, flopy 3.11; modes split = two GWF models vs one model,
lgr = flopy Lgr parent/child + well (`--exchange plain|gnc|xt3d`, `--field well|linear`), transport = GWT-GWT
plume, gwe = GWE-GWE warm block, splitter = flopy Mf6Splitter; each holds its single-model or uniformly fine
twin in `WS/ref` and passes `scripts/check_exchange.py`). Physics: gwf-, gwt-, gwe-builder. Evidence: `details.md`.
**Units:** m and days. An exchange row is `cellid_model1, cellid_model2, IHC, CL1, CL2, HWVA [, aux] [, boundname]`.

## 1. Choose

| The user says | Implement as | Pitfalls |
|---|---|---|
| "refine around a well/river", one model is fine | DISV quadtree or nested (disv-builder), DISU if refinement differs by layer (disu-builder): one grid, one output | details: when |
| "LGR", "parent/child", "inset model", keep DIS in both | `Lgr(..., refine_mask, ncpp, ncppl)` at xllp = yllp = 0; parent IDOMAIN = refine_mask; child origin = lgr.xll/yll; `get_exchange_data(angldegx=True, cdist=True)`; GNC on the exchange (`--mode lgr --exchange gnc`) | P1, P3, P4, P7, P9, P12-P14 |
| anisotropic K, or no GNC wanted at the LGR interface | `xt3d=True` on the exchange + aux ANGLDEGX, CDIST (`--exchange xt3d`); never with GNC | P3, P12, P14 |
| "split the model", "two connected models", one model per region | hand-built rows (`--mode split`) or `Mf6Splitter.split_multi_model(labels)` (`--mode splitter`) | P1, P2, P16, P17 |
| solute / heat across the interface | one GWT (GWE) per GWF + a GWT-GWT (GWE-GWE) exchange with the SAME rows, gwfmodelname1/2, `adv_scheme` = the models' scheme (`--mode transport` / `gwe`) | P5, P6, P15 |
| several models to solve | ONE IMS for all GWF models, one for all GWT; GWF IMS first; BICGSTAB with GNC | P11, P14 |
| "pathlines / travel time" through several models | not possible in MF6 6.8.1 (no PRT-PRT exchange): build ONE flow model (DISV refinement) | P10 |
| head, C or T at (x, y) across models; exchange flow | `tools_exchange.value_at_sim`, `model_at`, `exchange_flows`; never one model's file alone | P8, P9 |

## 2. Pitfalls (tested on MF6 6.8.1 / flopy 3.11.0)

- **P1 Silent. Cellid of model 1 (exgmnamea) first in every row.** Split swapped: max |dh| 1.658 m, normal run; LGR (child cellid first): MF6 SIGSEGV with no error report (details.md P1).
- **P2 Silent. HWVA = face width (IHC>0), CL1/CL2 = centre-to-face, IHC 1 sideways, every face listed.** HWVA ×10 0.064 m, CL = centre distance 0.064 m, IHC 0 0.661 m, one row missing 0.068 m (details.md P2).
- **P3 Silent. Coarse-fine LGR faces need GNC or XT3D on the exchange.** Linear field 0.039 m plain vs 3e-10 (GNC/XT3D); vs fine twin 0.019 / 0.0020 / 0.0075 m; Thiem 1.70/1.69/1.96 % (details.md P3).
- **P4 Silent. Parent IDOMAIN must be 0 under the child (Lgr refine_mask).** IDOMAIN 1: 1.174 m vs the fine twin, linear field 0.267 m; Thiem (child < 350 m, parent beyond) still 1.96 % (details.md P4).
- **P5 Silent. GWF-GWF without the GWT-GWT (GWE-GWE) exchange: nothing crosses.** Plume C rose to 340 (initial 100), east part 0; GWE max |dT| 142.9 °C; budgets 0.00 %, check_gwt PASS (details.md P5).
- **P6 Silent. The GWT/GWE exchange ADV scheme defaults to UPSTREAM.** Next to TVD models: max |dC| 5.26 of 63.7 (8 %), |dT| 1.16 °C; set `adv_scheme` as in the models (details.md P6).
- **P7 Silent. flopy 3.11 `Lgr` CDIST is wrong when xllp/yllp ≠ 0.** 2165–2308 m instead of 60–72 m: heads 0 m, child specific discharge up to 6.0 % in 132 cells; build Lgr at 0, 0 (details.md P7).
- **P8 Silent. Each model has its own head, budget and grb file.** mf6_read.value_at on the parent next to the child: parent cells only (19.213 vs 19.191 m; was 1e29 before the masking fix); child heads read with the parent grb: 18.65 vs 15.54 m; 2 FLOW-JA-FACE records per step (details.md P8).
- **P9 Silent. MF6 ignores XORIGIN/YORIGIN, every reader uses them.** Child left at 0, 0: heads identical, value_at(350, 350) gave 15.54 m (well area) vs 19.88 m (details.md P9).
- **P10 Silent. PRT does not cross a GWF-GWF exchange.** Particles stop on the interface (x = 750 m) after 30613–83158 d vs 1929–3863 d in one model, istatus 5 as normal; no PRT6-PRT6 exchange (details.md P10).
- **P17 Silent. flopy Mf6Splitter: split_model() drops GWT; split_multi_model() omits ADV_SCHEME and SAVE_FLOWS.** GWF + GWT split by split_model → gwf_0, gwf_1 only; multi: |dC| 5.26 until fixed (details.md P17).
- **P11 Loud. Both models of an exchange in ONE solution (IMS).** "Two models are connected in a GWF exchange but they are in different solutions" (GWT the same) (details.md P11).
- **P12 Loud. Aux ANGLDEGX is required for XT3D on the exchange and for specific discharge.** "requires that ANGLDEGX be specified as an auxiliary variable because ... specific discharge" (details.md P12).
- **P13 Loud. flopy `ModflowGwfgwf(gncdata={...})` raises TypeError.** "'NoneType' object is not callable": use `exg.gnc.initialize(**lgr.get_gnc_data())` (details.md P13).
- **P14 Loud. GNC on an exchange needs BICGSTAB, and not with XT3D.** CG: "ASYMMETRIC COEFFICIENT MATRIX ... USE BICGSTAB"; both: "Ghost node correction not supported combined with XT3D" (details.md P14).
- **P15 Loud. GWT-GWT rows must equal the GWF-GWF rows (value, order) with gwfmodelname1/2 in order.** One row fewer or names swapped: "Cannot find GWF-GWF exchange when connecting GWT model" (details.md P15).
- **P16 Loud. Exchange model names must be models of mfsim.nam.** "Exchange has invalid (unrecognized) model name(s): GWF_EAST" (details.md P16).

## 3. Workflow

1. **Restate** as in gwf-builder, plus: why several models (not DISV/DISU), each model's grid, origin
   and cell size, the interface (rows, coarse-fine ratio), GNC or XT3D on the exchange, the solutions.
2. **Copy the template** (`--mode split|lgr|transport|gwe|splitter`); keep the PITFALL comments that apply.
   Set `save_flows=True` and `print_flows=True` on every exchange, `boundnames` to label rows.
3. **Run and check:** `python skills_v2/tools/check_all.py WS` (runs `check_exchange.py` once per simulation;
   direct: `python skills_v2/exchange-builder/scripts/check_exchange.py WS`). Options: `--ref REFWS [--ref-tol V]
   [--exclude-r R]` (a single-model or uniformly fine twin in `WS/ref`: a split must match to ~1e-6),
   `--thiem Q T R1 R2 ...` (heads read across models), `--gnc on|off --xt3d on|off`. Solution and
   transport-mirror checks run even when MF6 failed (geometry needs the .grb files). Per-model checks
   (check_gwf, check_gwt) PASS on P4/P5 models: only check_exchange sees them. Selftest:
   `python skills_v2/exchange-builder/scripts/selftest.py --exe ./.bin/mf6 [--keep DIR]` (~3-5 min on a shared node).
4. **Read results** with `tools_exchange.py` (to merge into `skills_v2/tools/mf6_read.py`):
   `value_at_sim(ws, x, y, text="HEAD"|"CONCENTRATION"|"TEMPERATURE", time, layer|z)` (all models),
   `model_at(ws, x, y)` → (model, cellid), `exchange_flows(ws, exchange)` (+ = model 1 → model 2).
   mf6_read `value_at` / `budget_term` work on ONE model with ITS grb and lst (exchange term:
   `budget_term(lst, "FLOW-JA-FACE", package="GWF-GWF_<n>")`, n = position in the EXCHANGES block).
   Splitter: `mfs.reconstruct_array({0: a0, 1: a1})`.
5. **Report** as gwf-builder, plus the models and cells per model, the exchange rows and coarse-fine ratio,
   GNC/XT3D, the exchange flow, and the twin or Thiem error.

## 4. Hand-offs

- Flow physics → gwf-builder; refinement inside ONE model → disv-builder (DISV) or disu-builder (DISU, GNC).
- Transport/heat physics → gwt-builder, gwe-builder; pathlines → prt-builder on a single flow model (P10).
- Not covered (untested here): DISV/DISU parent or child models in check_exchange geometry (DISU: SKIP),
  vertical LGR (ncppl > 1, IHC 2), MVR between models, Newton on the exchange, parallel MF6.
