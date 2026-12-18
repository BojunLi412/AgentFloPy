# Exchange builder: details

Evidence for every pitfall in SKILL.md §2, and the longer notes (when several models, test setups, the
mode results, what does NOT matter, reading recipes). All numbers were tested on MF6 6.8.1 / flopy 3.11.0
with `reference/exchange_template.py`; `scripts/selftest.py` reproduces them (10 template cases, 15
negative controls that must FAIL, the CDIST, split_model and PRT measurements, the reader tests; 3-5 min).

**Units:** m and DAYS. **Numbering:** flopy takes 0-based cellids; exchange files, budget records and MF6
messages are 1-based. **Naming:** MF6 names an exchange `<TYPE>_<n>` (e.g. `GWF-GWF_1`, `GWT-GWT_4`), n =
its position in the EXCHANGES block of mfsim.nam (the flopy `pname` is not used in budgets).

## Test setups (template constants)

*split*: 2 layers (top 20, bottoms 10/0 m), 20 rows × 30 columns of 50 m (1500 × 1000 m), K 50/20 and
K33 5/2 m/d with a K = 5 m/d lens across the interface (layer 1, rows 5–8, columns 12–19), CHD 25 m west
and 22 m east (both layers), RCH 2e-4 m/d, WEL −800 m³/d in layer 2 row 11 column 23. Split at column 16:
`gwf_w` = columns 1–15, `gwf_e` = columns 16–30 (XORIGIN 750); 40 exchange rows (2 layers × 20 rows),
IHC 1, CL1 = CL2 = 25 m, HWVA 50 m, aux ANGLDEGX 0, CDIST 50. WS/ref = the same domain as one model `gwf`.
*transport*: split + GWT per part, initial plume C = 100 in rows 9–12, columns 8–11 (both layers),
porosity 0.25, α_L 20 m, α_T 2 m, TVD, 3000 d in 150 steps. *gwe*: the same with GWE, background 10 °C,
block 35 °C, ktw/kts 0.58/2.5 W/m/°C × 86400, solid 840 J/kg/°C, 2650 kg/m³.
*lgr*: parent `gwf_p` 1 layer, 21 × 21 cells of 100 m (top 10, bottom 0, K 10 m/d, T = 100 m²/d), CHD
20 m on the perimeter cells; parent rows/columns 8–14 replaced by the child `gwf_c` (Lgr ncpp 5: 35 × 35
cells of 20 m, origin 700, 700), WEL −500 m³/d at (1050, 1050) in the child. 140 exchange rows, 112 of
them coarse-fine (child centre offset along the parent face). *linear field*: no well, CHD = 20 − 0.002x
− 0.001y on the parent perimeter: the exact answer everywhere. WS/ref = a uniformly fine model (101 × 101
cells of 20 m from x = y = 40 m, CHD on the line of the parent CHD centres): 10201 cells vs 392 + 1225.

## When several models (and when not)

| Need | Use | Tested result |
|---|---|---|
| finer cells around a well or river, one model is acceptable | DISV quadtree/nested (disv-builder) or DISU + GNC (disu-builder) | one grid, one head file, mf6_read works directly |
| keep structured DIS everywhere, a separate inset/child output, or a child that already exists | LGR: parent + child GWF models, GWF-GWF exchange with GNC | `--mode lgr --exchange gnc`: 0.0020 m vs the fine twin (r ≥ 50 m), Thiem 1.69 % |
| one large model cut into parts (organisation, parallel MF6) | hand-built rows or Mf6Splitter | heads = the single model to 1.07e-14 m |
| transport or heat through the parts | GWT-GWT / GWE-GWE mirroring the GWF-GWF exchange | C to 3.9e-12, T to 2.7e-12 of the single model |
| pathlines through several models | not possible (P10): one flow model | — |

Cost of several models: an exchange to build and check (P1, P2, P15), one IMS per model type (P11), and
every result read per model or with `tools_exchange` (P8). Use them only for one of the rows above.

## Mode results (selftest)

| Case | Compared with | Result |
|---|---|---|
| split | one model | max \|dh\| 1.07e-14 m |
| split-xt3d (XT3D on the exchange) | one model | 7.7e-11 m |
| lgr plain / gnc / xt3d | fine twin, r ≥ 50 m | 0.0191 / 0.0020 / 0.0075 m |
| lgr plain / gnc / xt3d | Thiem, r1 = 100 m, r = 200, 400, 800 m (4 directions, across models) | 1.70 / 1.69 / 1.96 % |
| lgr linear field plain / gnc / xt3d | exact formula (fine twin) | 0.0389 m / 3.2e-10 / 1.6e-10 m (1.4e-9 / 1.4e-9 m vs the fine twin) |
| transport (GWT-GWT) | one GWF + GWT model | max \|dC\| 3.9e-12 (plume max 63.7 at 600 d) |
| gwe (GWE-GWE) | one GWF + GWE model | max \|dT\| 2.7e-12 °C |
| splitter (Mf6Splitter.split_multi_model, fixed) | one GWF + GWT model | heads 1.07e-14 m, C 3.9e-12 |

Exchange flow: split 1559.81 m³/d west → east (identical in both budget files, row by row); lgr 500.000
m³/d parent → child = the pumping rate; GWT-GWT 141.44 mass/d at 3000 d. Every model budget 0.00 %.

## Things that do NOT matter (tested)

- Order of the models in mfsim.nam (east before west): max |dh| 4.8e-11 m.
- CL1/CL2 split 0.2/0.8 instead of 0.5/0.5 with the same sum and the same K on both sides: 1.07e-14 m
  (only CL1 + CL2 enters the harmonic mean when K1 = K2; with K1 ≠ K2 it does matter: use the true distances).
- XT3D on an orthogonal (split) exchange: 7.7e-11 m.
- XT3D on the LGR exchange with CG instead of BICGSTAB: ran, same heads (0.007544 m vs the fine twin).
- CDIST on the heads (plain, GNC, XT3D): 0 m (it only feeds specific discharge, P7).

### P1 Exchange cellid order: model 1 first

Every row is `cellidm1 cellidm2`, model 1 = `exgmnamea`. The split with the two cellids swapped in all
40 rows (`swap=True`: the west row became (k, i, 0) of gwf_w joined to (k, i, 14) of gwf_e) is still a
valid list of cells in both models (same shape): MF6 terminated normally, max |dh| 1.658 m vs the single
model (mean 0.793 m). LGR rows with the child cellid first (exgmnamea still the parent) refer to child
rows/columns up to 34 in a 21 × 21 parent: MF6 6.8.1 crashed, "forrtl: severe (174): SIGSEGV", with no
ERROR REPORT. `Lgr.get_exchange_data()` lists the PARENT first: exgmnamea = the parent. check_exchange:
"cells active and sharing a face (model 1 cellid first)" FAILs (40 of 40 rows: "the cells share no face
(centres 1450 m apart)"), and the face-coverage and continuity checks fail too (gradient ratio 92.9).

### P2 Row geometry: HWVA, CL1/CL2, IHC, every face

Split twin, one change at a time (MF6 always terminated normally, budgets 0.00 %):

| Change | max \|dh\| vs one model | check_exchange |
|---|---|---|
| HWVA × 10 (width × thickness = 500 instead of 50 m) | 0.0640 m | HWVA = face width FAIL |
| CL1 = CL2 = 50 m (centre distance each, sum 100) | 0.0642 m | CL1/CL2 FAIL |
| IHC = 0 on the horizontal interface | 0.661 m | IHC matches the geometry FAIL |
| first row left out (one face no-flow) | 0.0685 m | every face has an exchange row FAIL (1 of 40) |

For IHC > 0 MF6 takes the thickness from TOP/BOTM; HWVA is the face width. For IHC = 0 HWVA is the plan
overlap area (Lgr writes delr × delc of the child cell). check_exchange recomputes the shared face of each
row from the two .grb files in world coordinates (XORIGIN/YORIGIN), and probes every edge of every active
cell of both models to list the faces that need a row.

### P3 Coarse-fine LGR faces need GNC or XT3D on the exchange

On the LGR interface the line between a parent and a child centre is not normal to the face for 112 of
140 rows (ncpp 5: only the middle child of each parent face is aligned). Plain CVFD then biases the
flow. Linear field (exact answer): max error 0.0389 m plain, 3.2e-10 m GNC, 1.6e-10 m XT3D. Well vs the
fine twin (r ≥ 50 m): 0.0191 / 0.0020 / 0.0075 m. Thiem (r1 = 100 m) passes in all three (1.70 / 1.69 /
1.96 %): it does not see this error. check_exchange WARNs "coarse-fine faces corrected" when neither is on;
`--gnc on|off --xt3d on|off` FAIL when the exchange differs from the stated intent.
GNC: `exg.gnc.initialize(filename=..., **lgr.get_gnc_data())` (P13): 140 GNC rows (one per exchange row,
`0 0 0` with α 0 where no correction is needed), numalphaj 1, ghost nodes in the parent (model 1).

### P4 Parent IDOMAIN must be 0 under the child

`Lgr(refine_mask=...)`: 0 = replaced by the child. With the parent IDOMAIN left at 1 under the child,
the area is two parallel aquifers joined only at the child's edge: MF6 runs normally, budgets 0.00 %.
Heads vs the fine twin: 1.174 m (r ≥ 50 m); linear field 0.267 m. Thiem read from the child inside
350 m and the parent outside: 1.96 % (passes); read with value_at_sim over both overlapping models:
55.8 %. check_gwf PASSes on both models. check_exchange: "no active cells of gwf_p and gwf_c overlap"
FAIL (1274 cells), and 2065 of 2205 parent-child faces without a row.

### P5 Missing GWT-GWT (GWE-GWE) exchange

GWF-GWF present, both parts with a GWT model coupled by GWF6-GWT6, no GWT6-GWT6 exchange: MF6 runs,
every budget 0.00 %, check_gwt PASSes on both GWT models. The west model loses water through the
interface (in its flow budget) but no mass: the plume concentrates against the interface, C 1.32× the
single-model mass in the west at 600 d, 7.8× at 1500 d, 335× at 3000 d (C up to 340 at 2260 d, initial max 100);
the east part stays at C = 0 (mass ratio 0.000). GWE: max |dT| 142.9 °C at 3000 d (west 161.6 °C, the
east cells colder than any boundary). check_exchange: "GWT-GWT exchange mirrors GWF-GWF" FAIL. The
continuity test alone does NOT catch it (ratio 2.45 < 5 for GWE: the pile-up also steepens the in-model
gradient), so the mirror test is the one that counts.

### P6 The transport exchange ADV scheme defaults to UPSTREAM

`ModflowGwtgwt(adv_scheme=...)` (GWE: `ModflowGwegwe`) is separate from the models' ADV package; omitted
it is UPSTREAM. TVD models with an UPSTREAM exchange vs the single TVD model: max |dC| 5.26 at 600 d
(plume max 63.7, 8 %), 2.72 at 1500 d, 0.45 at 3000 d; east mass 1.09× / 0.95× / 1.08× the single model.
GWE: max |dT| 1.16 / 1.40 / 0.90 °C. `adv_scheme="TVD"`: 3.9e-12. DSP_XT3D_OFF / CND_XT3D_OFF on the
exchange are also separate (check_exchange WARNs when they differ from the models; not quantified here).

### P7 flopy 3.11 Lgr CDIST is wrong when xllp/yllp ≠ 0

`Lgr.get_exchange_data(cdist=True)` adds the parent origin to the child centres twice and never to the
parent centres. Parent at xllp = 1000, yllp = 500: CDIST 2164.5–2307.6 m instead of 60.0–72.1 m (the
true horizontal centre distances; at xllp = yllp = 0 exact). CDIST does not enter the heads (0 m with
plain, GNC and XT3D) but feeds the specific discharge of the exchange cells: with the plain exchange
|q| changed in 132 child cells, up to 6.0 % (parent up to 0.65 %); with XT3D on the exchange 0 cells.
GWT dispersion and PRT use that specific discharge. Fix: build Lgr at xllp = yllp = 0 (the rows do not
depend on the origin) and place both models with DIS xorigin/yorigin. check_exchange "CDIST = centre
distance" FAILs 140 of 140 rows. It judges CDIST (and ANGLDEGX) only where MF6 reads them: specific discharge
(NPF SAVE_SPECIFIC_DISCHARGE, a coupled GWT DSP / GWE CND, PRT), XT3D on the exchange or K22/ANGLE1 (ANGLDEGX);
GWT-GWT never reads CDIST (flopy dfn). Otherwise INFO. A used CDIST off by <= 25 % (e.g. CL1 + CL2 = 15 m
instead of 15.81 m on an offset coarse-fine face) is INFO, up to x2 WARN, beyond FAIL.

### P8 Reading outputs across models

Each model writes its own `<name>.hds`, `<name>.cbc`, `<name>.lst` and `<dis file>.grb`; GWT/GWE models
write no .grb (use their GWF model's). On the lgr model:
- `mf6_read.value_at(gwf_p.hds, gwf_p.dis.grb, 660, 1050)` returned 1.0e29 (690: 4e29, 710: 6e29) before
  2026-09-30: the bilinear stencil mixed the inactive parent cells under the child (1e30). Now value_at
  leaves inactive / dry neighbours out: 19.213 m at 660 and 690 (parent only; value_at_sim 19.191 / 19.124,
  fine twin 19.191), and the 1e30 marker at 710 (inside an inactive parent cell). At x = 640 it is right
  (19.231 m). Still one model only: use value_at_sim across the interface.
- `value_at(gwf_c.hds, gwf_c.dis.grb, 690, 1050)`: ValueError "outside of the model area": the 50 m band
  between the last parent centre and the child edge belongs to neither interpolation.
- the child head file read with the PARENT grb: 18.6507 m at (1050, 1050) vs the true 15.5391 m, no error.
- `CellBudgetFile.get_data(text="FLOW-JA-FACE")` returns 2 records per step: the model's own FLOW-JA-FACE
  (imeth 1, NJA values) and the exchange (imeth 6, 140 rows: node, node2, q, ANGLDEGX, CDIST; paknam
  `GWF-GWF_1`, modelnam2 = the other model); `[-1]` is the exchange record, not the flow-ja-face array.
- `tools_exchange.value_at_sim(ws, x, y)` interpolates over the active centres of all models: within
  0.0034 m of the fine twin at (1050, 1050), (690, 1050), (650, 1050), (1500, 300) on the GNC model, and
  exact (1e-12) across the transport split.
- exchange flow: `tools_exchange.exchange_flows(ws)` (+ = model 1 → model 2) gave 500.000 m³/d on lgr;
  `mf6_read.budget_term("gwt_e.lst", "FLOW-JA-FACE", package="GWT-GWT_4", t0=1500)` = 6451.1 mass/d =
  exchange_flows(ws, "split.gwtgwt", time=1500).

### P9 XORIGIN/YORIGIN: MF6 ignores them, every reader uses them

The child DIS without xorigin/yorigin (left at 0, 0): heads identical to the placed child (max |dh| 0 m;
MF6 joins cells only through the exchange rows), but the grb puts the child at (0..700, 0..700):
`mf6_read.value_at(gwf_c.hds, gwf_c.dis.grb, 350, 350)` = 15.539 m (the well-cell head) where the true
head at world (350, 350) is 19.877 m; plots and GridIntersect place wells wrongly in the same way.
check_exchange: rows "share no face (centres 919.3 m apart)" and 1274 overlapping cells FAIL.
Child origin = `lgr.xll`, `lgr.yll` (+ the parent's own origin when the Lgr is built at 0, 0, P7).

### P10 PRT does not cross a GWF-GWF exchange

Split flow model, one PRT model per GWF model (GWF6-PRT6 each, one EMS), 8 particles released at x = 125 m
in the west part, `extend_tracking=True`. Single-model PRT: the particles end at x 1104–1450 m (well and
east CHD) after 1929–3863 d. Split: all 8 end ON the interface (x = 750.0 m) after 30613–83158 d, with
istatus 5 like the single-model ends; prt_e has 0 records. The exchange flow is not a face flow of the
west PRT grid, so the velocity at the east face is ~0 and particles creep to it. A PRT6-PRT6 exchange
line in mfsim.nam stops MF6: "Idm selector subcomponent not found; component="EXG", subcomponent="PRTPRT""
(flopy 3.11 has no ModflowPrtprt either). Build pathline models on ONE flow model (DISV refinement).

### P11 Both models of an exchange in one solution

Two IMS, one per GWF model: "Two models are connected in a GWF exchange but they are in different
solutions. GWF models must be in same solution: GWF_W GWF_E". The same for two GWT IMS: "... in a GWT
exchange ... GWT models must be in same solution: GWT_W GWT_E". One IMS for all GWF models, one for all
GWT/GWE models, the GWF IMS created first (gwt-builder P10). check_exchange names the solutions.

### P12 Aux ANGLDEGX is required for XT3D and for specific discharge

XT3D on the exchange without aux: "GWF-GWF exchange GWF-GWF_1 requires that ANGLDEGX be specified as an
auxiliary variable because XT3D is enabled". Plain exchange without aux while NPF saves specific
discharge (the template does, for GWT/PRT): "... because specific discharge is being calculated in one or
both groundwater models". `Lgr.get_exchange_data(angldegx=True, cdist=True)` + `auxiliary=["ANGLDEGX",
"CDIST"]`. flopy also refuses rows shorter than the declared aux ("only has 6 entries, minimum ... 8").

### P13 flopy GNC on a GWF-GWF exchange

`ModflowGwfgwf(..., gncdata={"numgnc": ..., "numalphaj": ..., "gncdata": ...})` raises
`TypeError: 'NoneType' object is not callable` in flopy 3.11 (build_child_package finds no GNC class for a
simulation-level package). Works: `exg = ModflowGwfgwf(...)` then
`exg.gnc.initialize(filename="lgr.gnc", **lgr.get_gnc_data())`, which writes `GNC6 FILEIN lgr.gnc` in the
exchange options.

### P14 GNC on an exchange needs BICGSTAB, and never with XT3D

GNC with CG: "EXCHANGE **GWF-GWF_1** PRODUCES AN ASYMMETRIC COEFFICIENT MATRIX, BUT THE CONJUGATE GRADIENT
METHOD WAS SELECTED. USE BICGSTAB INSTEAD." GNC and XT3D on the same exchange: "Ghost node correction not
supported combined with XT3D for exchange GWF-GWF_1". (XT3D alone with CG ran, see "do NOT matter".)

### P15 The GWT-GWT rows mirror the GWF-GWF rows

MF6 matches each GWT-GWT exchange to its GWF-GWF exchange by the rows. One row fewer in the GWT-GWT
exchange, or gwfmodelname1/2 swapped: "Cannot find GWF-GWF exchange when connecting GWT model GWT_W with
exchange GWT-GWT_4 to GWF model GWF_W. Note: GWF-GWF and GWT-GWT need identical exchange data (both in
value and order) for the match to succeed." Build both from the same row list.

### P16 Model names in the exchange

`GWF6-GWF6 split.gwfgwf gwf_w gwf_east` (no such model): "Exchange has invalid (unrecognized) model
name(s): GWF_EAST". Names are case-insensitive in MF6 (written upper case in messages).

### P17 flopy Mf6Splitter

`Mf6Splitter(sim).split_model(labels)` on a simulation with GWF + GWT (labels = model number per (row,
col)) returned only gwf_0 and gwf_1: the GWT models were dropped without a warning (the GWT IMS file is still written).
`split_multi_model(labels)` splits both (gwf_0, gwf_1, gwt_0, gwt_1, GWF-GWF + GWT-GWT + 2 GWF-GWT
exchanges, XORIGIN 750 on the east part) but writes the GWT-GWT exchange without ADV_SCHEME (UPSTREAM
next to TVD models: max |dC| 5.26 at 600 d, the same as P6) and both exchanges without SAVE_FLOWS (no
per-row exchange budget). Setting `adv_scheme="TVD"` and `save_flows=True` on the exchange packages
(`new._exchange_files`) gives heads 1.07e-14 m and C 3.9e-12 vs the single model. Results go back to the
original grid with `mfs.reconstruct_array({0: a0, 1: a1})` (keys = model numbers, not names).

## check_exchange.py: what each test catches

| Test | Catches |
|---|---|
| both models in one solution; model names exist | P11, P16 (before MF6 says it) |
| cells active and sharing a face (model 1 first) | P1, P9, wrong model order in the row |
| IHC / HWVA / CL1-CL2 / ANGLDEGX / CDIST vs the geometry | P2, P7 |
| every face between the models has a row | P2 (missing row), P4 |
| no active cells of two GWF models overlap | P4, P9 |
| coarse-fine faces corrected (WARN) | P3 |
| GWT-GWT / GWE-GWE mirrors GWF-GWF; ADV_SCHEME; XT3D_OFF (WARN) | P5, P15, P6, P17 |
| normal termination, every model budget | P13/P14 runs, any MF6 error |
| out of model 1 = into model 2 (every saved time, budget files) and the .lst exchange net | a broken exchange record; WARN without SAVE_FLOWS (P17) |
| interface continuity (gradient across a row ≤ 5 × in-model) | P1 (ratio 92.9); weak for transport (P5: 2.45) |
| --ref twin; --thiem across models | P1-P6, P17 in numbers |
