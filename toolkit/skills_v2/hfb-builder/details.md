# HFB builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. All tested on
MF6 6.8.1 / flopy 3.11.0 (Python 3.12).

**Test setup behind the numbers below unless stated ("series" setup):** one row of 101 cells of
10 m × 10 m, one confined layer 0-10 m (icelltype 0), K = 10 m/d, CHD 20 m in column 1 and 10 m in
column 101 (centres 1000 m apart), a slurry wall K_wall = 1e-3 m/d, b_wall = 0.5 m, so
HYDCHR = K_wall / b_wall = 2e-3 1/d, between columns 51 and 52. Steady state.
No wall: Q = 10.000 m³/d. With the wall: Q = 1.6667 m³/d, analytical
q = ΔH / (L/K + b_wall/K_wall) = 10 / (100 + 500) = 0.016667 m/d × 100 m² = 1.666667 m³/d;
head jump between the two cell centres 8.3500 m, of which the wall takes q·b_wall/K_wall = 8.3333 m.

**Template:** `reference/hfb_template.py`, modes series, partial (+ partial-lowk reference),
multilayer (+ multilayer-lowk reference), disv. `scripts/selftest.py` runs all of them and three
negative controls; `test_tools_hfb.py` tests the readers in `tools_hfb.py`.

**Units:** m and DAYS. HYDCHR = K_wall / b_wall in **1/d** (P2, P3). A negative HYDCHR is a
multiplier (P1). HYDCHR = 0 is an impermeable wall (tested: Q = 0.000000 m³/d, Normal termination).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 A negative hydchr is a conductance multiplier, not a wall property

mf6io: "if HYDCHR is negative, |HYDCHR| multiplies the conductance between the two cells".
Tested (series setup): −0.1 → Q 9.1743 m³/d (the one connection has 0.1 × its conductance of
100 m²/d; the 1000 m strip hardly notices); −1.5 → Q 10.0334 m³/d, MORE than without a wall
(10.000): the "barrier" is a conduit. The multiplier ignores the wall thickness and K; only use it
for a known conductance ratio (calibration factor). `check_hfb` FAILs a multiplier > 1 and WARNs
every negative value; `hfb_flows` reports the applied multiplier (−0.1 back-calculated exactly).

### P2 hydchr is K_wall / b_wall (1/d), not K_wall

Tested: K_wall = 1e-3 m/d passed as HYDCHR (b = 0.5 m wall): Q 0.9091 vs 1.6667 m³/d (−45.5 %),
wall head drop 9.09 vs 8.33 m. The error factor is b_wall: a 2 m thick wall would be 4× too
leaky, a 5 cm sheet pile 20× too tight. `--series` catches it (45.5 % → FAIL; selftest negative
control); without an analytical twin nothing does: `hfb_flows` back-calculates exactly the value
you typed.

### P3 Units: only the time unit converts; K in m/s must be × 86400

HYDCHR = K/b has units 1/time: the length unit cancels. Tested:
- K_wall = 1.157e-8 m/s over 0.5 m typed without × 86400 (HYDCHR 2.3e-8): Q 2.3e-5 m³/d, the wall
  is effectively impermeable (86400× too tight). `check_hfb` WARNs 0 < HYDCHR < 1e-7 1/d.
- b_wall typed in cm (50 instead of 0.5 m): Q 0.01996 (−98.8 %).
- K in ft/d and b in ft (both converted or both not): Q 1.666667, identical to m/d and m.
`hydchr_of(k_wall, b_wall, k_units="m/s")` converts. TDIS `time_units` is only a label (gwf P4).

### P4 Listing a face twice doubles the wall; the order of cellid1/cellid2 does not matter

Tested: ((0,0,51),(0,0,50)) gives Q 1.6667 exactly like ((0,0,50),(0,0,51)); only the sign of
the flow reported by `hfb_flows` (q > 0 = cellid1 → cellid2) flips. The same face listed twice
(same or swapped order, e.g. when pairs are built by looping over the cells on both sides of a
line) gives Q 0.9091 = two walls in series (each entry back-calculates to HYDCHR/2 = 1e-3).
No message. `check_hfb` FAILs duplicates.

### P5 A diagonal or curved wall is a staircase: both faces of every step, each weighted by its orientation

HFB sits on cell faces. On DIS a wall at an angle becomes a staircase: each step needs BOTH its x-face
and its y-face. Tested: 50 × 50 cells of 10 m, K 10 m/d, b 10 m, HYDCHR 1e-4 1/d, diagonal from the
SW to the NE corner, CHD 20 m on the NW-side boundary cells, 10 m on the SE side:

| barrier | faces | Q (m³/d) |
|---|---|---|
| none | 0 | 7032.65 |
| x-faces only (one per row) | 49 | **5389.30** (water passes the gaps) |
| full staircase | 98 (980 m) | 9.7678 |
| full staircase, HYDCHR × 0.707 | 98 | 6.9135 |
| true diagonal: triangle DISV mesh with the line as a constraint, 87 edges (707.1 m) | 87 | 7.0555 |

**Mechanism.** A trace of length L at angle a to the x axis becomes x-faces of total length L|sin a| and
y-faces of total length L|cos a|: L(|cos a| + |sin a|), up to √2 L at 45°. With the fault's hydchr on every
face the staircase passes (|cos a| + |sin a|)× too much across the wall (c_eff/c measured 1.160, 1.301,
1.362, 1.411 at 10, 22.5, 30, 45°, identical at dx 10 and 5 m: refining does not help).

**Rule (per face; ModelMuse's "distribute conductivity among all sections").** hydchr_face = hydchr ×
|n_trace · n_face| (unit normals; n_trace of the trace segment that crosses that face, so curved and bent
traces use their local direction). For a straight trace at angle a to the x axis: **x-faces** (between two
columns, normal along x: the vertical legs) × |sin a|, **y-faces** (between two rows, the horizontal legs)
× |cos a|. Σ weight × face length = L, and every face passes the true normal flux q_n |n_trace · n_face|
for uniform flow: exact at any angle, cell size and barrier strength. `barriers_along_line(grb, xy,
hydchr, layers)` returns the HFB rows with these values (one or several traces, closed outlines, per-trace
hydchr and layers, idomain respected, crossing faults combined in series, open trace ends clipped to the
trace). Its faces: every connection whose centre-to-centre segment crosses the trace an odd number of
times, after shifting the trace by 1e-7 × the grid extent along a fixed oblique direction, so a trace
through cell centres still gives one closed, leak-free staircase.

**Evidence (2026-10 investigation, `scratch/investigations/staircase/`, and `test_staircase.py`).** Confined
layer K 10 m/d, b 20 m, fault hydchr 0.005 1/d (strong) unless stated.

| test | truth | unscaled | uniform factor (old `staircase_factor`) | per-face (now) |
|---|---|---|---|---|
| uniform flow normal to a straight fault, 0–60°, dx 10 and 5 m (R 1000 m) | analytic | +9.5 to +22 % flow | within 0.35 % | 0.000 % |
| same, hydchr 0.5 1/d (weak), dx 10 | analytic | +0.3 % flow, c_eff/c 1.10–1.41 | c_eff/c 0.956–0.983 | c_eff/c 1.000 |
| well 2000 m³/d 105 m from the fault, 10–60°, dx 10 (R 1000 m) | aligned grid, same dx | +9.5 to +23.2 % | 0.14–0.56 % | +0.16 / 0.28 / 0.30 / 0.56 % (10 / 22.5 / 30 / 45°) |
| same, dx 3.33 m | aligned dx 3.33 | +9.5 to +22.7 % | ≤ 0.10 % | ≤ 0.10 % |
| radial flow through a quarter-circle fault (r 200 m), dx 10 / 5 | analytic | +21.7 / +21.8 % | −8.5 % (chord factor 0.707 < 0.785) | +0.10 / +0.01 % |
| S-curve fault (one sine wave, 500 m, amplitude 80 m), dx 10 / 5 | per-face at dx 2.5 m | +26.2 / +27.2 % | −13.8 / −14.8 % | +1.9 / +0.8 % |
| circular fault (a 150 m) in uniform flow, inside gradient, dx 10 / 5 | analytic A = 2caG/(K+2ca) | +27.1 / +25.2 % | NaN (closed: no chain ends) | +2.6 / +1.3 % |
| two parallel faults (hydchr 0.005 and 0.02) in one call | analytic | – | NaN (two chains) | max head error 2e-7 m |
| traces through cell centres (0° along a row, 45° diagonal, 30° one centre) | analytic | – | NaN, 2-face hole (30°) | one piece, 0.000 % |

The S-curve and circle errors are first order in dx (open ends and the ring position are resolved to half a
cell) and halve with the cell size; they are not a weighting bias (the quarter-circle radial case, where
every face carries normal flux, is within 0.1 %). Earlier note (bench3 MPT06 review): rotated-grid
true-length test, uniform factor (× 0.803) within 0.3–0.7 %, unscaled 11 % too fast at 20 m and 10 m cells.

**The superseded uniform factor** (`staircase_factor` = chain end-to-end distance / face length, × hydchr on
every face) has the right total only for a straight trace; it uses the CHORD, so curved or bent traces come
out too tight (quarter circle −10 % in conductance, S-curve −16 %, a grid-following L −29 %), and it is NaN
for a closed outline, two faults in one list, barriers without layer 0, or a hole (the old pairs_along_line
skipped the connections of a cell centre lying exactly on the trace). Kept for old scripts.

**Check.** `check_hfb` audits every barrier piece (`staircase_audit`: local trace direction from the piece,
ratio = face length / weighted length): the same hydchr on every face of a piece with ratio > 1.01 (any
angle above about 0.6°, curved and closed traces included; the old rule warned only between about 13 and
77°) → WARN; per-face weights → PASS; one face family left at the fault value while the other is weighted →
FAIL; a missing or NaN hydchr (flopy writes a NaN hydchr as nothing, MF6 then stops reading gwf.hfb) → FAIL;
two pieces ending within two faces of each other away from the grid edge → WARN (a hole?).

**Sources.** ModelMuse help, "HFB: Horizontal Flow Barrier Package Pane"
(https://water.usgs.gov/nrp/gwsoftware/ModelMuse/Help/hfb_horizontal_flow_barrier_pane.html): the zigzag
"is thus much longer than the angled flow barrier they represent. Thus, there is more area through which flow
could occur in the numerical model than in the conceptual model", and HYDCHR "can be reduced by a factor of
Sin(a) or Cos(a)" (its Fig. 32: × cos a on the leg parallel to x, × sin a on the leg parallel to y), the
choice "Distribute conductivity among all sections"; a second choice closes the step faces (hydchr 0) and
multiplies the others by 1/cos a (tested: same totals within 0.2 %, but c_eff 0.90–0.95 for a weak barrier).
MF6 documentation (TM 6-A55, HFB Package; mf6io HFB): a barrier lies on the shared face of two horizontally
(or vertically) adjacent cells, C_barrier = K_barrier Δv Δw / L_barrier is proportional to the face width,
hydchr = K / width; Fig. 4-8 shows a feature "represented in the grid as a series of six horizontal flow
barriers". It says nothing about the extra length of a zigzag or any angle adjustment.

### P6 Barriers between vertically adjacent cells ARE accepted and block vertical flow

mf6io: CELLID1/CELLID2 must be "horizontally or vertically adjacent". Tested: a 4-layer column
(5 m layers, K33 1 m/d, 10 × 10 m, CHD 20 on top, 10 at the bottom): no HFB Q 66.667 m³/d; HYDCHR
0.01 between layers 2 and 3 → Q 8.6957 = 10 / (3/20 + 1/(0.01 × 100 m²)) exactly (face = plan
area); −0.5 → 50.000 (multiplier). Two-layer row, barriers on all 11 vertical pairs: 146.49 →
18.97 m³/d. Conversely a barrier on horizontal faces does nothing to vertical flow (P8). For a
clay layer use a low K33 layer (gwf-builder); use vertical HFB only for a thin sheet (liner,
geomembrane) and say so. `check_hfb` WARNs vertical pairs.

### P7 Unconfined cells: the barrier scales with the SATURATED thickness (mean; upstream with NEWTON)

Series setup with icelltype 1, top 25 m (and 20 m: identical results), heads 20 → 10 m:

| run | Q (m³/d) | face height used |
|---|---|---|
| Picard | 2.49968 | mean saturated thickness of the two cells, 15.26 m |
| Dupuit + thin wall q = HYDCHR·(h1+h2)/2·(h1−h2) (analytical) | 2.50000 | — |
| NEWTON | 3.01423 (+20.6 %) | upstream saturated thickness, 19.23 m (Dupuit with upstream: 3.0111) |
| same as confined, 20 m thick | 3.33333 (+33 %) | full thickness |

Picard matches the thin-wall Dupuit solution; NEWTON uses the upstream saturated thickness (as
for the aquifer conductance) and passes more water through the wall where the head drop is
large. `hfb_flows` models both (applied HYDCHR back-calculated to 0.002 in both runs). Report the
formulation, and prefer Picard for a wall with a large head drop unless Newton is needed for
drying cells.

### P8 A partially penetrating wall only acts on the listed layers

Mode multilayer: cross-section, 3 confined layers of 10 m, K 10 m/d isotropic, CHD 40 → 30 m,
cutoff wall (HYDCHR 2e-3) through layers 1-2 only:

| wall | Q (m³/d) |
|---|---|
| none | 30.303 |
| layers 1-2 (template) | 29.107 (−3.9 %); only 0.237 m³/d crosses the wall, the rest passes under it |
| layers 1-2 as a 0.5 m low-K column (multilayer-lowk) | 29.086 (HFB +0.07 %, heads within 0.004 m) |
| layers 1-3 (fully penetrating) | 5.008 (series: 10 / (99 + 500) × 300 m²) |

A wall "keyed into the aquitard" must list every layer down to it, and the layer below must
really be an aquitard (low K33), or the wall is bypassed. Report the flow under the wall.

### P9 XT3D + HFB on non-orthogonal faces: the barrier is applied to the two-point part only

Mode disv (triangle mesh, wall on mesh edges, series setup in a 1000 × 100 m channel,
HYDCHR 2e-3):

| NPF | flux through the wall vs analytic | max head error |
|---|---|---|
| XT3D off (template) | +0.27 % | 0.023 m |
| XT3D on | **+4.64 %** | **1.07 m** at the wall (45 of 1058 cells > 0.1 m) |

Diagonal wall of P5 on the triangle mesh: XT3D on 6.871 vs off 7.056 m³/d (−2.6 %). Without a
wall XT3D is exact on this mesh (4.7e-8 m). On orthogonal faces (DIS) XT3D + HFB is exact
(staircase 9.7678 with and without XT3D; series 1.6667). So on DISV grids with barriers keep XT3D
off and accept the small non-orthogonality error, or make the faces near the wall orthogonal.
`check_hfb` FAILs XT3D with any barrier face skewed > 1° (disv --xt3d: 6.7-23.4°). check_disv
WARNs "XT3D off" on the same mesh: expected here, say why in the report.
Side note: with XT3D, the sum of the positive CHD flows includes circulation between CHD cells of
the same head (1625.49 m³/d vs net 6.87 m³/d here): read net flows (`hfb_flows`, budget IN − OUT).

### P10 A low-K cell column is not a wall unless it is as thin as the wall

Tested (series setup): K_wall = 1e-3 m/d in the whole 10 m column: Q 0.0990 vs 1.6667 m³/d (17×
too little: resistance 10/1e-3 instead of 0.5/1e-3). The equivalent cell K is
Δx / (b_wall/K_wall + (Δx − b_wall)/K) = 0.019962 m/d → Q 1.66681 (+0.008 %). Mode partial: the
wall as K_wall in 10 m cells 369.02 vs 384.70 m³/d (−4.1 %; flow around the end dominates); as a
0.5 m column 384.70 vs HFB 384.94 (+0.06 %). Grid convergence of the partial wall (HFB / 0.5 m
low-K column): Δx 10 m 384.94 / 384.70, 5 m 384.66 / 384.38, 2.5 m 384.51 / 384.20. HFB on the
coarse grid is as good as a finely resolved low-K wall; the check's `--ref` compares them.

### P11 A barrier touching an inactive cell is dropped with only a warning

flopy stops at construction ("Cellid (0, 1, 51) is outside of the active model grid") only if
idomain was set before the HFB package. Set afterwards (or with `verify_data` off), MF6 runs:
"2 HFBs READ" of 3, WARNING "HFB connection between inactive cell(s) will be excluded: (1,2,51)
to (1,2,52)" at the end of mfsim.lst, Normal termination (tested, 3-row strip: Q 3.5242). The
barrier was usually meant for the next active face, which stays open. `check_hfb` FAILs it.
(idomain −1 cells behave the same: Q 29.6256 = the no-barrier value.)

### P12 flopy period keys are 0-based; an empty list removes all barriers

HFB data carry over between periods like other list packages. Tested, 2-3 steady periods:
`stress_period_data={1: bars}` writes PERIOD 2 → period 1 has no wall (Q 10.000, then 1.6667).
`{0: bars, 1: []}` writes an empty PERIOD 2 block → the wall disappears in period 2 (Q 1.6667 →
10.000). Use `{0: bars}` for a permanent wall. `read_hfb(ws, kper=)` applies the same rules.

### P13 HFB has no budget term: the wall flow is inside FLOW-JA-FACE

Tested: the cbc holds only FLOW-JA-FACE, DATA-SPDIS and CHD; the .lst budget lists only CHD.
`budget_term(..., "HFB")` has nothing to read. Use `hfb_flows(ws)` (flow per barrier, head drop,
applied HYDCHR) or sum FLOW-JA-FACE over the barrier connections (`barrier_flow` in the template).

## Loud pitfalls (MF6 or flopy stops)

### P14 Non-adjacent pairs stop MF6

Tested: ((0,0,50),(0,0,52)) → "HFB no. 1 is between two unconnected cells: (1,1,51) and (1,1,53)"
and "ERROR OCCURRED WHILE READING FILE 'gwf.hfb'"; the same cell twice gives the same message.
Messages are 1-based (flopy input 0-based). A diagonal neighbour ((i,j),(i+1,j+1)) is not connected
either: build staircases (P5). A cellid outside the grid is stopped by flopy ("Cellid (0, 0, 50)
is outside of the model grid (1, 20, 20)").

## Notes

**maxhfb** is only an allocation size: maxhfb = 1 with 2 barriers ran and applied both
(Q 0.9091). Set it to the number of entries anyway.

**Modes and verification (selftest):**

| mode | compared with | result |
|---|---|---|
| series | q = ΔH/(L/K + 1/HYDCHR), wall drop q/HYDCHR | Q 1.6667, drop 8.3333 m: 0.00 % |
| partial (60 % wall from the south edge) | partial-lowk (0.5 m column K_wall) | inflow 384.943 vs 384.698 (0.06 %), heads 0.0045 m; wall flow 23.78 m³/d = 6 % of Q, 94 % passes round the end (no wall: 505.05 analytical) |
| multilayer (layers 1-2 of 3) | multilayer-lowk | 29.107 vs 29.086 (0.07 %), heads 0.004 m |
| disv (triangles, XT3D off) | series analytic | flux +0.27 %, wall drop +0.28 % |
| xfail K as HYDCHR | series | −45.5 % → FAIL |
| xfail disv --xt3d | skew rule + series | +4.64 % → FAIL |
| xfail HYDCHR −1.5 | multiplier > 1 | FAIL |

**How hfb_flows back-calculates HYDCHR.** C_eff = q/(h1 − h2); C_aq = w·T1·T2/(T1·cl2 + T2·cl1),
T = K × (saturated) thickness, cl = perpendicular distance centre → face (DIS: Δx/2; DISV: from the
vertices; K22 for DIS y-faces); face area = w × mean saturated thickness (upstream saturated
thickness for both under NEWTON; plan area for vertical pairs); HYDCHR_eff = 1/(1/C_eff − 1/C_aq)/area.
This reproduced the input to < 1e-10 in every run above except XT3D on skewed faces (0.33-3.1 %).
Not handled: DISU, anisotropic K on DISV, alternative cell averaging (logarithmic, amt-lmk).

**Placing barriers from a line.** DIS: `rows = barriers_along_line(grb, [(x0, y0), (x1, y1), ...], hydchr,
layers)` → `ModflowGwfhfb(stress_period_data={0: rows})`: the complete staircase with per-face hydchr (P5);
a list of traces places several faults, a trace whose last point equals its first is a closed outline,
coordinates are model-local unless `world=True`, `report=True` adds per trace the face length, weighted
length, trace length and the cell centres found on the trace. `pairs_along_line` gives the same faces
without hydchr. DISV: build the mesh with the line as a constraint (flopy Triangle: add the line as polygon
edges, as in the disv mode) so the barrier lies on edges (weights 1; test_staircase.py world_disv). Voronoi
cells do not have edges on the line, so it becomes a zig-zag: `barriers_along_line` weights those faces by
their own normals too, but that is not validated numerically, and where the trace meets the domain edge
the zig-zag ends at the nearest boundary vertex (template channel, 28 triangle edges: weighted length 357 m
for a 405 m trace); prefer a mesh with the trace as a constraint.
