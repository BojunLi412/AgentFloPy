# DISU builder: details

Evidence for every pitfall in SKILL.md §2, and the longer notes (when DISU, grid routes, GNC,
check commands). All numbers were tested on MF6 6.8.1 / flopy 3.11.0 unless marked "mf6io rule".
The template `reference/disu_template.py` has four modes: dis2disu (a DIS model as DISU),
quadtree (Gridgen quadtree + GNC around a well; `--grid nested` for a cvfdutil parent/child grid),
layered (Gridgen refinement that differs by layer) and pinchout (a pinched-out aquitard). Each
passes `scripts/check_disu.py` against a DIS twin or Thiem. `scripts/selftest.py` runs them all,
eleven cases that must FAIL, and the `tools_disu.py` reader tests (~2 min).

**Units:** m and DAYS, as in gwf-builder. **Numbering:** flopy takes 0-based node numbers (JA,
cellids, GNC) and writes 1-based files; MF6 messages are 1-based. A DISU cellid is the 1-tuple `(node,)`.

**Test setups** (template constants): *dis2disu* = 3 layers, 15 x 21 cells of 50 m, top 30, bottoms
20/15/0 m, K 10/0.05/20 and K33 1/0.005/2 m/d, CHD 40 m (west) and 35 m (east) in every layer, RCH
5e-4 m/d, WEL −300 m³/d in layer 3 row 7 col 12. *quadtree* = 2000 m square, 25 x 80 m base cells,
Gridgen levels 1/2/3 within 400/160/60 m of a well at (1005, 1005), 1378 nodes, K = 10 m/d, 10 m
thick (T = 100 m²/d), CHD 20 m on the perimeter, WEL −500 m³/d. *linear field* = the quadtree grid
with CHD h = 20 − 0.002x − 0.001y on the perimeter nodes and no well (exact answer everywhere).

## When DISU (and when not)

DISU is a node list with explicit connections: each node has its own TOP, BOT and AREA, and
JA lists its neighbours in any direction. Use it only when DIS or DISV cannot represent the grid:

| Need | Tested route | Why not DISV |
|---|---|---|
| refinement that differs by layer (fine only in the pumped aquifer) | Gridgen `add_refinement_features(..., layers=[k])` -> `get_gridprops_disu6()` + `get_gridprops_gnc6(dis_type="disu")` | DISV repeats one layout in every layer |
| pinched-out layer | DIS/DISV with IDOMAIN −1 gives the SAME heads (0 m difference, `--mode pinchout`); DISU only when combined with the row above | DISV works here |
| a DIS model someone wants as DISU | `flopy.utils.gridutil.get_disu_kwargs(..., return_vertices=True)`: heads identical to the DIS (0 m) | - |
| nested / quadtree grids with ghost nodes | Gridgen (GNC from Gridgen) or `cvfdutil.gridlist_to_verts` -> `disv_to_disu()` -> `flopy.utils.gnc.get_gnc` | DISV + GNC works too (same Gridgen quadtree as DISV, `get_gridprops_gnc6()` default dis_type: linear field 0.0185 → 3.6e-15 m); DISU only with the rows above |
| particle tracking | not possible on DISU (P21): use DISV | - |

Cost of layer-varying refinement (layered mode, 2 layers): upper layer at 20 m over a 10 m well
layer = 1231 + 1378 nodes, max error vs a 10 m DIS 0.0024 m at r ≥ 50 m; the same refinement in both
layers = 1378 + 1378 nodes, 0.0009 m (GNC). Upper layer left at 80 m: 748 + 1378 nodes (Gridgen
still refined some upper cells), 0.034 m (P5). Gridgen `get_gridprops_disu6` lists the 4 corners of
each cell (no hanging vertices): fine for DISU, where connections come from JA.

## Grid routes (all tested on this env)

| Route | flopy tool | Status here |
|---|---|---|
| DIS -> DISU | `get_disu_kwargs(nlay, nrow, ncol, delr, delc, top, botm, return_vertices=True)` | works, heads identical; `return_vertices=False` drops VERTICES, CELL2D and ANGLDEGX (P12, P13) |
| quadtree, per layer | `Gridgen(..., model_ws=, exe_name=)`, `add_refinement_features(features, "polygon", level, layers)`, `build()`, `get_gridprops_disu6()` (repair_asymmetry=True), `get_nodelay()` | works; its ANGLDEGX, HWVA and CL12 pass every check_disu geometry test |
| ghost nodes (Gridgen) | `get_gridprops_gnc6(dis_type="disu")` | works: 216 records, numalphaj 2 (the contributing cell repeated, 0.125 + 0.125); default dis_type="disv" fails (P17) |
| ghost nodes (any grid) | `flopy.utils.gnc.get_gnc(UnstructuredGrid, iac=, ja=, ihc=)` -> `get_gridprops_gnc6(rec, dis_type="disu")` | works on the cvfdutil nested grid (56 records), all aligned |
| nested parent/child | `cvfdutil.gridlist_to_verts([parent, child])` -> `get_disv_gridprops` -> template `disv_to_disu()` | works at ratio 3 (parent IDOMAIN 0 under the child) |
| any DISV layout + layers + pinch-outs | template `disv_to_disu(vertices, cell2d, top, botm, active, connect_through=True)` | works; equals get_disu_kwargs on a structured grid (0 m) |
| Voronoi | `flopy.utils.voronoi.VoronoiGrid.get_disu6_gridprops()` exists | not tested here (use disv-builder for Voronoi) |

## GNC: what it buys, implicit vs explicit, vs XT3D

On a quadtree or nested grid the line between a coarse and a fine cell centre is not normal to
their shared face. Plain CVFD then biases heads (P4). GNC puts a ghost node in the coarse cell n on
the line through the fine cell m's centre normal to the face, interpolated from n and its
neighbours j: h_ghost = (1 − Σα) h_n + Σ α_j h_j. XT3D fixes the same error in a different way.

| Grid, test | none | GNC implicit | GNC explicit | XT3D |
|---|---|---|---|---|
| quadtree, linear field max error | 0.0185 m | 3.6e-15 m | 3.6e-15 m | 3.6e-15 m |
| quadtree, Thiem max rel. error (r1 = 50 m) | 0.82 % | 0.34 % | 0.34 % | 1.15 % |
| nested ratio 3, linear field | 0.0246 m | 3.6e-10 m | - | 1.7e-10 m |
| nested ratio 3, Thiem (r1 = 100 m) | 1.66 % | 1.61 % | - | 1.68 % |
| 2 layers, same refinement, vs 10 m DIS (r ≥ 50 m) | 0.0064 m | 0.0009 m | - | 0.0061 m |

Implicit and explicit GNC gave heads 3.8e-10 m apart (quadtree well). Implicit makes the matrix
non-symmetric (BICGSTAB); explicit also ran with CG. GNC and XT3D cannot be combined (P18). GNC
also costs nothing measurable here (0.06-0.08 s per run). The nested Thiem check needs r1 ≥ 4 cells:
with r1 = 50 m (1.9 child cells of 26.7 m) it gave 5.25 % for every option (interpolation error).

## Pitfalls


## Silent: the run finishes normally and the answer is wrong

### P1 HWVA is the face WIDTH for IHC=1 and the horizontal AREA for IHC=0

Tested (dis2disu): vertical HWVA set to the cell width 50 m instead of the area 2500 m²: Normal
termination, max |dh| 0.379 m vs the DIS twin. MF6 checks only that HWVA is symmetric. check_disu
compares vertical HWVA with the footprint overlap (shapely) and horizontal HWVA with the shared
edge length, when VERTICES/CELL2D are given; without them only HWVA ≤ the smaller AREA.

### P2 A removed (pinched-out) cell needs a direct connection between the cells above and below

Pinchout mode: aquitard (layer 2) thickness 0 in rows 5-9, cols 8-12. DISU without those 25 cells
and with layer 1 connected straight to layer 3 (IHC 0, HWVA = area): identical to DIS with IDOMAIN −1
(0 m). The same cells removed WITHOUT the through connection: Normal termination, max |dh| 0.464 m
(well cell 36.548 vs 36.691 m, layer-1 window mean 37.790 vs 37.419 m). check_disu FAILs "every node
connected to the nodes below it" (25 nodes). For comparison, keeping an ACTIVE 0.01 m aquitard cell
in DIS gave 0.011 m; a 0.01 m gap between the connected cells gave 0.0002 m (MF6 accepts gaps).

### P3 MF6 does not check GNC weights or the n/m order

Linear-field error on the quadtree (correct GNC 3.6e-15 m, no GNC 0.0185 m): all α × 0.5 → 0.0092;
× 2 (Σα 0.5) → 0.0181; × 4 (Σα = 1.0) → 0.0533; × 6 (Σα = 1.5) → 0.0865; n and m swapped → 0.0528;
contributing cell j on the wrong side → 0.0363 m. Every run had Normal termination and a 0 %
budget. With the well: × 4 still passed Thiem (1.17 %); n/m swapped gave 10.41 %. flopy's
`get_gridprops_gnc6(check=True)` rejects Σα ≥ 1 only for its own records. check_disu FAILs Σα
outside (0, 1), n not coarser than m, and a ghost node (1 − Σα)c_n + Σα_j c_j that does not lie on
the normal through c_m (× 4: off by 60 m; swapped: 35 m).

### P4 Coarse-fine faces without GNC or XT3D bias heads

Numbers in the GNC table above: linear field 0.0185 m (quadtree) and 0.0246 m (nested) without a
correction, ~1e-10 with GNC or XT3D. Thiem differences hide most of it (0.82 % without GNC).
check_disu counts the connections whose centre line is offset along the face (432 on the quadtree)
and WARNs if some are covered neither by a GNC record nor by XT3D.

### P5 Refinement that differs by layer: keep vertical neighbours within about one level

Layered mode vs a 10 m DIS twin (same 80 m perimeter ring, CHD 40 m inside the edge), r ≥ 50 m:
well layer at 10 m under an upper layer left at 80 m (`--top-level 0`): max error 0.0343 m (none
and GNC alike: Gridgen ghost nodes are horizontal only, the coarse-over-fine vertical connections
stay uncorrected), XT3D 0.0088 m. Upper layer at 20 m (template default): 0.0024 m with GNC
(RMSE 0.0004). The error was almost uniform in the refined zone (RMSE 0.027-0.031 m for r < 200 m),
an offset from the coarse upper layer over the steep cone, not a local error. Normal termination
in all cases. Without a DIS twin nothing flags it: build one (`--ref`).

### P6 AREA is per node and feeds RCH, EVT and STO

dis2disu with AREA = 1 for every node: Normal termination, max |dh| 0.350 m (recharge 2500 × too
small). Connections do not use AREA (vertical flow uses HWVA). check_disu compares AREA with the
polygon area.

### P7 CL12 is the distance from the node centre to the shared face; vertical CL12 is ignored

Horizontal CL12 doubled (the centre-to-centre distance): max |dh| 0.510 m. Vertical CL12 × 1e-6,
× 0.1 and × 10: 0.0 m change: MF6 6.8.1 computes vertical conductance from TOP/BOT, so wrong TOP/BOT
changes it (P19) and a wrong vertical CL12 does not. On a coarse-fine face the two CL12 values
differ (40 m and 20 m on an 80/40 m face). check_disu compares CL12 with the geometric distance.

### P8 ANGLDEGX: angle of the outward face normal from +x, counter-clockwise (0 E, 90 N, 180 W, 270 S)

90 and 270 swapped (dis2disu): heads identical (0 m) but specific discharge qy flipped sign
(−0.00844 → +0.00844 m/d at node 704): wrong arrows, wrong particle directions, no error. With XT3D
the same swap stopped MF6 with "Simulation convergence failure". Gridgen and get_disu_kwargs use the
right convention (all 5520 Gridgen angles within 1° of the face normal). check_disu FAILs a mismatch
over 1° where MF6 reads ANGLDEGX (NPF XT3D, SAVE_SPECIFIC_DISCHARGE, K22/ANGLE1, a coupled GWT DSP / GWE CND /
PRT); otherwise it is INFO: the heads do not depend on it (a bench model with centre-line angles, 243.4 vs
270, no specific discharge, gave the right answer).

### P9 IDOMAIN 0 on DISU keeps the user node numbering; the grb has the reduced connections

One node set to IDOMAIN 0 (dis2disu): heads still (1, 1, 945) with 1e30 at that node; package
cellids stay user node numbers; the grb NJA dropped from 5769 to 5756 and FLOW-JA-FACE has 5756
values. Index FLOW-JA-FACE with the grb IA/JA (`MfGrdFile(...).ia/.ja`), never with the input JA.

### P10 A 2-tuple cellid (k, icell) on DISU is silently cut to its first number

`[(2, 159), -300]` on the dis2disu grid: flopy wrote node 3 ("1 3 -3.0E+02" in the WEL file), no
warning; Normal termination; max |dh| 1.953 m vs the DIS twin. Use `(node,)`, from the builder's node
map or `tools_disu.cellid`. Only `--ref` catches it.

### P11 Readers that assume layers: mf6_read's cellid was silently wrong on DISU (fixed)

Before the merge (to 2026-09-30), on a DISU grb: `value_at`, `series_at` and `drawdown_at` raised
NotImplementedError; `icell` raised TypeError ("cannot unpack non-iterable int"); `cellid(..., z=)`
raised TypeError; `cellid(grb, x, y, layer=2)` RETURNED `(2, 159)`, a 2-tuple that P10 turns into
node 3. Any helper that builds a cellid from a layer index has this trap on DISU. mf6_read now routes
DISU grids to the tools_disu functions: `cellid(grb, x, y, layer=2)` raises ValueError (DISU has no
layer index), `cellid(..., layer=2, nodelay=[...])` and `cellid(..., z=)` return `(789,)`, and
value_at/series_at/drawdown_at/icell take `z=` / `nodes=` / `layer=` + `nodelay=`. Tested (selftest
`tools`): equal to the DIS twin at node centres (|dh| < 1e-9), node/icell/cellid equal, and the
z-slice in the pinch-out window equals the DIS layer 3. `budget_term` on the cbc works (WEL −300.0).

## Loud: MF6 or Python stops with an error

### P12 VERTICES and CELL2D are optional in MF6 but needed for everything else

`get_disu_kwargs(..., return_vertices=False)`: MF6 ran normally, but the grb had no VERTICES/CELLX:
flopy printed "could not set model grid", `MfGrdFile(...).modelgrid` is None, `PlotMapView` raises
AssertionError ("A model grid instance must be provided"), no intersect, no mf6_read/tools_disu
lookups, and check_disu can only SKIP the geometry checks. Always pass vertices and cell2d.
DISU CELL2D has one row per NODE (not per layer).

### P13 ANGLDEGX is required for XT3D, specific discharge and GWT/GWE dispersion

Without ANGLDEGX: `save_specific_discharge=True` → "ANGLDEGX not provided in discretization file.
ANGLDEGX required for calculation of specific discharge."; NPF XT3D → "ANGLDEGX is not specified in
the DIS package, but XT3D is active: GWF/XT3D"; GWT on DISU with DSP (XT3D on by default) → the
same for GWT/XT3D (DSP `xt3d_off` ran; see disv-builder P10 before switching it off).

### P14 HWVA must be symmetric

One horizontal HWVA × 1.5: "Error in array: HWVA. Array is not symmetric in positions: 18 and 122 ...
For node 4 connected to node 25". Gridgen round-off does this: keep `get_gridprops_disu6(repair_asymmetry=True)`.

### P15 JA: each node's own number first, then its neighbours in ASCENDING order, and symmetric

Diagonal not first: "Cell 6 must have its first connection be itself. Found: 5". JA passed 1-based to
flopy (it adds 1 again): the same message for every cell. Off-diagonal entries not sorted (MF6 6.8.1):
"Error in array: JA. Entries not sorted for row: 1. Offending entries are: 316 and 2". A connection
listed one way only: "JA. Array does not have symmetric counterpart in position 5 for cell 2 connected
to cell 1". check_disu names each of these, even after MF6 failed.

### P16 DISU has no IDOMAIN −1

IDOMAIN −1 on one node: "Invalid idomain value -1 specified for node 468". Remove the cell and
connect the cells above and below yourself (P2; template `disv_to_disu(active=..., connect_through=True)`).

### P17 Gridgen `get_gridprops_gnc6()` defaults to dis_type="disv"

On a DISU model it returns `((0, 157), (0, 182), ...)` cellids; `ModflowGwfgnc` then raises
MFDataException / IndexError ("Error occurred while adding dataset gncdata"). Pass `dis_type="disu"`.

### P18 GNC cannot be combined with XT3D; implicit GNC needs BICGSTAB

GNC + NPF XT3D: "The XT3D option cannot be used with the GNC Package." Implicit GNC with IMS
`linear_acceleration="CG"`: "MODEL GWF PRODUCES AN ASYMMETRIC COEFFICIENT MATRIX, BUT THE CONJUGATE
GRADIENT METHOD WAS SELECTED. USE BICGSTAB INSTEAD." Explicit GNC with CG ran (linear field 3.6e-15 m).

### P19 TOP and BOT are per node, and a lower node's top may not be above the node over it

A scalar top (every node at the model top 30 m): "Top elevation (30.0000) for cell 316 is above bottom
elevation (20.0000) for cell 1. Based on node numbering rules cell 316 must be below cell 1." A top of
length ncpl (315 of 945): flopy MFDataException "Unable to set data "top" layer 0. Data is not in a
valid format." IHC = 0 on a horizontal connection gives the same "Top elevation" message.

### P20 IHC = 1 on a vertical connection crashes MF6 without an error report

All vertical connections marked IHC = 1 (dis2disu): "forrtl: error (65): floating invalid" during
the solve, no ERROR REPORT in mfsim.lst. check_disu's "IHC matches elevations" names the pairs.

### P21 PRT has no DISU

flopy 3.11 has `ModflowPrtdis` and `ModflowPrtdisv` only. A PRT name file edited to DISU6 (with the
GWF DISU file): "Programming error in memory manager. Variable 'NCELLDIM' in '__INPUT__/PRT' cannot
be assigned". Use a DISV grid for particle tracking (disv-builder, prt-builder). GWT and GWE do have
DISU classes (`ModflowGwtdisu` ran; P13).

## Check commands

`check_all.py WS` runs check_disu on every DISU flow model (check_gwf and check_disv skip DISU).
Direct calls:
```bash
python scripts/check_disu.py WS --ref WS/ref --ref-tol 1e-6                      # DIS twin (dis2disu, pinchout)
python scripts/check_disu.py WS --thiem -500 100 50 100 200 400 --gnc on --xt3d off
python scripts/check_disu.py WS --ref WS/ref --exclude-r 50 --ref-tol 0.01       # layered vs 10 m DIS
python scripts/selftest.py --exe ./.bin/mf6                                       # whole skill, ~2 min
```
The connectivity and geometry checks run from the input even when MF6 failed. `--ref` accepts a
DIS, DISV or DISU twin: each DISU node is compared with the reference interpolated in the reference
nodes spanning the node's mid elevation. Thiem: use r1 ≥ 4 cells of the well region.

## Reading results: tools_disu.py

`skills_v2/tools/mf6_read.py` reads DISU output (its DISU branch came from `tools_disu.py`, which now
wraps it and keeps the geometry helpers check_disu uses). A DISU "layer" is chosen
by `z=` (elevation slice: every node whose BOT ≤ z ≤ TOP; works across pinch-outs), `nodes=` (the
builder's node map) or `layer=k, nodelay=[...]` (Gridgen `get_nodelay()`). Functions: `value_at`,
`series_at`, `drawdown_at` (Delaunay-linear on the selected wet centres, exact at centres),
`node_at` / `cellid` (0-based `(node,)`) / `icell` (1-based), `heads` ((nodes,) array), `layer_nodes`.
Point location needs VERTICES/CELL2D (P12). `tools_disu.test()` is run by the selftest.
