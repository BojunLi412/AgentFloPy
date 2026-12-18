# GWF builder: details

Evidence for every pitfall in SKILL.md §2. Tested on MF6 6.6.2 and re-verified on
MF6 6.8.1 / flopy 3.11.0 unless marked "mf6io rule" (a documented MF6 input rule).

**Units:** m and DAYS. K in m/d (m/s × 86400), Q in m³/d, recharge in m/d
(mm/yr ÷ 365000), Ss in 1/m, conductance C = K_bed·L·W/M_bed in m²/d.

The template `reference/gwf_template.py` has six modes (confined, recharge, ghb,
unconfined, well, theis), each passing `scripts/check_gwf.py` against an analytical
solution (linear, parabolic, series-resistance, Dupuit, Thiem, Theis).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 "Unconfined" needs NPF `icelltype=1`

With 0, T = K·(top−botm) whatever the head. Tested (1D, K = 10 m/d, L = 1000 m,
h = 10 → 5 m above base, top 20 m): midpoint head 7.500 m with `icelltype=0` vs Dupuit
7.906 (`icelltype=1`: 7.906, max error 3e-5 m). With R = 1e-3 m/d: 8.125 vs 9.354 m
(max error 1.29 m), and the left CHD flow changed sign (+0.505 inflow vs −0.120 outflow
m³/d). The old `src/agent/build_gwf.py` hardcodes `icelltype=0`: every unconfined
request ran confined. Detect: `check_gwf.py --profile dupuit` on a 1D twin.

### P2 Transient unconfined also needs STO `iconvert=1` and an explicit `sy`

Tested (Q = 500 m³/d, water table 10 m, K = 10, 1 d): correct model s(50 m) = 0.058 m
(Theis with S = Sy = 0.2: 0.058). Old-code settings (`icelltype=0, iconvert=0, sy=0`):
1.352 m, 23 × too large. `icelltype=1` with `iconvert=0` (storage from Ss only) can dry
the well cell or fail to converge, depending on the setup. Omitting `sy` is no error:
flopy writes 0.15 (P11).

### P3 Only STO decides steady vs transient

No STO, or `steady_state={0: True}`: steady with no warning. Tested (Theis mode):
s(50 m, t = 0.0094 d) = 3.784 m for both vs 0.858 transient (Theis 0.876). STO with no
period flags ran transient in 6.6.2, but the .lst then prints no "IS TRANSIENT" line:
write `transient={0: True}`. The flag carries into later periods (mf6io rule; tested
nper = 2: s grew 2.21 → 2.61 m in period 2). Never infer the regime from nper/nstp as
the old code does. Detect: always pass `--expect steady|transient` (judged from the STO
budget terms; truly zero storage reads as steady).

### P4 TDIS `time_units` is only a label (mf6io rule)

Tested: K in m/d with `time_units="HOURS"`, perlen = 24 simulates 24 days:
s(50 m) = 3.759 m vs 2.704 for the intended 1 d (+39 %). The Theis check still passes
(the model is self-consistent), so only the `--time-units UNIT` check catches this. Convert
every input to one unit. Without `--time-units` check_gwf only reports the TDIS and DIS
units as [INFO]: SECONDS, MINUTES or UNDEFINED are valid when every input uses them.

### P5 Side names ("top", "north", "left")

The old code maps "top" to all of layer 0. In a 1-layer model that puts CHD on every
cell: tested, drawdown 0.000 m everywhere vs 6.348 m in the well cell. Map "left/right"
to columns 0/ncol−1 and "north/top edge" to row 0; ask if unsure (map edge = row;
aquifer top/base = layer).

### P6 WEL q < 0 pumps, q > 0 injects (mf6io rule)

Tested q = +500: a +6.348 m mound instead of drawdown.

### P7 The well-cell head is not the well-bore head

It is the Thiem head at r_eq ≈ 0.20·Δx (square cells; the often-quoted 0.208 overstates
it and shifts a bore drawdown by ~0.5 %). Tested (Δx = 10 m): r_eq = 1.99 m; well-cell
s = 6.348 m, Thiem-corrected s at r_w = 0.1 m = 8.729 m. Compare with Thiem using head
differences at r ≥ 5Δx: r1 = 20 m (2Δx) gave 2.5 % error, r1 = 50 m gave 0.40 %.
(MAW models the bore itself: maw-builder.)

### P8 Asking for more than the aquifer can give (unconfined well)

Tested (unconfined, 10 m saturated, K = 10 m/d, CHD perimeter, template grid):
q = −600 m³/d → well cell HDRY (−1e30), WEL delivered 0 m³/d, Normal termination; only
signs: PERCENT DISCREPANCY −72.9 % (another tested setup: 200 %) and the HDRY. q = −300
was fine (h_w = 4.86 m). Remedy, tested: `newtonoptions="NEWTON"` + WEL
`auto_flow_reduce=0.1` (BICGSTAB, MODERATE) → no dry cell, h_w = 1.28 m, WEL delivered
−421.5 of −600 m³/d: report the shortfall. Newton alone failed to converge (loud,
MODERATE and COMPLEX); `auto_flow_reduce` without Newton changed nothing (still dry,
0 m³/d). Estimate first: h_w² ≈ h0² − |q|/(πK)·ln(R/r_eq).

### P9 RIV caps leakage at C·(stage − rbot) once head < rbot (mf6io rule)

Tested: stage 9, rbot 8, C = 0.1: head 2.10 m, inflow 0.100 m³/d; GHB with the same C:
0.636. RIV with rbot below the cell bottom ran with no error: check it yourself.

### P10 Zoned recharge must be an array

The old code takes `max()` of the entries. Tested zones 1e-3 / 1e-4 m/d: collapsed
input doubled the recharge (1.010 vs 0.551 m³/d) and raised the peak head 15.036 →
15.200 m. Pass `ModflowGwfrcha(recharge=array)`, one value per cell.

### P11 Omitted arrays are not errors: flopy writes defaults

Tested by writing `ModflowGwfic()`, `ModflowGwfnpf(icelltype=1)`,
`ModflowGwfsto(iconvert=1)`, `ModflowGwfdis` without top/delr/delc: files contain
`k CONSTANT 1.0`, `strt CONSTANT 1.0`, `sy 0.15`, `ss 1e-5`, `top 1.0`,
`delr/delc 1.0`. Pass every array. Worst case, **strt below botm**: 1D, top 20,
botm 5, CHD 15/10, `icelltype=1`: `strt=1.0` (the default) or −1 → 19 of 21 cells HDRY,
Normal termination; `strt=10` → correct profile (midpoint 12.91 m). Rewetting is off by
default (mf6io NPF rule), so start at or above the expected water table.

### P12 OC `printrecord=[("BUDGET","ALL")]`

Without it the .lst prints one budget per stress period, at its last step (tested:
nper = 1 × 10 steps → 1 table vs 10; nper = 3 → 3 vs 30), so errors in earlier steps go
unchecked.

### P17 A storativity S is not a specific storage

STO `ss` is specific storage (1/m) unless `storagecoefficient=True`; a storativity S (dimensionless, the
whole thickness) goes in as SS = S/b. Tested (`tools/audit_evidence/exp_sto.py` B: confined 25 m, K
18.288 m/d, S = 3e-4, Q = −1907.6 m³/d, r = 85 m; Theis 2.041 m at 1 d, 2.810 m at 10 d):
SS = S/b = 1.2e-5 gave 2.040 / 2.860 m; `storagecoefficient=True` with SS = S gave the same 2.040 /
2.860; SS = 3e-4 (S typed as SS) gave 0.977 / 1.742 m (−52 % / −38 %). bench3: ESP04 (haiku_bare,
qwen_agent: SS = 2e-4 for S = 2e-4, b = 20 m) and ESP06 haiku_agent (SS = 5e-4 for S = 5e-4, b = 25 m:
the pump never switched off). Detect: `tools/audit_defaults.py` rule sto-ss WARNs a confined S = SS·b
above 5e-3 (the usual confined range is 5e-5…5e-3) and prints SS, b and S per layer as INFO;
`check_gwf --theis Q T S ...` FAILs when its S differs from the model's SS·b.

### P18 With STO, a period is TRANSIENT unless STEADY-STATE says so

MF6 starts with ISS = 0 (transient); a PERIOD block changes the state only with the STEADY-STATE or
TRANSIENT keyword. Tested (`tools/audit_evidence/exp_sto.py` A: unconfined, well −500 m³/d, drawdown at
r = 100 m after day 1): STO with `transient={0: True}` 0.0096 m; STO with no PERIOD block 0.0096 m;
`transient={1: True}` only (period 2) 0.0096 m in period 1; `transient={0: False}` and
`steady_state={0: False}` (flopy writes an EMPTY `BEGIN PERIOD 1 / END PERIOD 1`) 0.0096 m;
`steady_state={0: True}` 0.925 m, as with no STO at all. bench3: 9 haiku_agent runs wrote
`transient={0: False}` (or `{0: False, 1: True}`) meaning "period 1 steady" (MFL01, MSP08, HFL04,
HFL07, HFL08, HHT01, HHT05, HPK02, HSP01), all wrong. Fix: `steady_state={0: True}` (plus
`transient={1: True}` for later periods); a steady model can also drop STO. Detect: audit rule
sto-transient FAILs an empty STO PERIOD block and WARNs a period 1 left at the default when it looks steady
(one time step, or a first PERIOD block after period 1).

### P19 Never override a setting the request fixes

bench3 HSP06 agent (`review/run_failures.md`): the request made only layer 1 convertible; the agent made
layers 2–3 convertible, invented Sy and added Newton with `auto_flow_reduce` (P8). The wells then fell
from 600 to about 60 m³/d and the neighbour's drawdown at day 60 was 0.048 vs 0.247 m; the same script with
only layers 2–3 confined gave 0.2477. The stated model was physically doubtful (layer-2 head −346 m), but
the requested and graded answer is the stated model. Fix: build what the request fixes (layer type, rate,
property, geometry), report an unphysical result as a limitation, and give the physically better model as
a sensitivity, not as the answer. Use AFR only when the rate is not prescribed or the question asks what the
well can deliver (tools/audit_defaults.py lists AFR as INFO wel-afr).

## Loud pitfalls (MF6 stops with an error; check_gwf prints the ERROR REPORT)

### P13 Tighten `inner_dvclose` with `outer_dvclose`

Tested: SIMPLE with only `outer_dvclose=1e-6` failed ("Simulation convergence failure",
step 23 of 40); adding `inner_dvclose=1e-8` converged.

### P14 Geometry and properties

botm ≥ top → "CELL (1,1,1) THICKNESS <= 0"; K ≤ 0 → "Hydraulic property K is <= 0".
Both tested.

### P15 Cellids are 0-based in FloPy, 1-based in MF6 messages

Tested col 101 of 101: "List entry 1 contains cellid (1,1,102) but this cellid is
invalid".

### P16 RIV stage < rbot

"RIVER STAGE (5.0000) IS LESS THAN RIVER BOTTOM (6.0000)".

Always call `run_simulation(silent=True, report=True)` and show the buffer tail on failure.

## Notes

### Sizing

Keep domain edges far from wells: radius of influence ≈ 1.5·√(T·t/S). Refine near
wells (the template grades 10 m → 954 m). Pre-check unconfined drawdown (P8); pass
every array and a `strt` above the cell bottoms (P11).

### Analytical check examples (template values)

```bash
python skills_v2/gwf-builder/scripts/check_gwf.py WS --expect steady --profile linear --hl 15 --hr 12
python skills_v2/gwf-builder/scripts/check_gwf.py WS --expect steady --profile dupuit --hl 10 --hr 5 --rch 1e-3 --k 10
python skills_v2/gwf-builder/scripts/check_gwf.py WS --expect steady --ghb 15 0.1 12 10 10   # BHEAD COND HR K B
python skills_v2/gwf-builder/scripts/check_gwf.py WS --expect steady --thiem -500 100 50 100 200 400   # Q T r1 r...
python skills_v2/gwf-builder/scripts/check_gwf.py WS --expect transient --theis -500 100 1e-4 20 20 50 100 --tmin 0.01
```

Verified template: Theis NRMSE 0.28 %; T off by 10 % gives 4.97 % (fails). For models
with no analytical twin, still run the base checks and a simplified twin.

### P20 Rotated anisotropy needs NPF XT3D

Step 2b (2026-10-29), task MFL05 (Haiku v2.6.2 and every earlier Haiku run): NPF K = 8, K22 = 1.6 m/d, ANGLE1 = 70 (strike N20E), no XT3D: dd_A 3.87 vs 3.61 m (+7 %), dd_B 3.10 vs 2.31 m (+34 %); the same model with XT3D gives the reference. The angle convention (90 - azimuth) was right in all 30 runs. audit_defaults rule npf-angle-xt3d FAILs ANGLE1 off the grid axes with K22 != K (or ANGLE2/3 with anisotropic K) without XT3D.


### P21 List input persists into later periods

Step 2b HSP03 (Haiku v2.5): recharge given only for the steady spin-up (rch = {0: ...}) continued through the 365 'no recharge' days: heads stayed higher, 45 vs 54 shut-downs, volume pumped 2.12e6 vs 1.77e6 m3 (+19 %). MF6 list input (mf6io): a period without a PERIOD block reuses the last one; an empty block switches the package off. audit_defaults rule list-persist WARNs (RCH / EVT / WEL only in a steady period 1 of a run with later transient periods).

