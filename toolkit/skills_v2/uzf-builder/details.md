# UZF builder: details

Evidence for every pitfall in SKILL.md §2, and the longer notes. All numbers were tested on
MF6 6.8.1 / flopy 3.11.0 with `reference/uzf_template.py` (modes column, et, hillslope, uzt)
and `scripts/check_uzf.py`. `scripts/selftest.py` runs all four modes and four negative
controls (no Newton on a stacked column, RCH on top of UZF, STO sy != thts − thtr, wrong eps
in `--kw`) in about 20 s. The column mode matches the kinematic-wave arrival time to 0.3 %.

**Units:** m and DAYS. vks in m/d (cm/s × 864), finf and pet in m/d (mm/yr ÷ 365000,
mm/d ÷ 1000), surfdep, extdp and ha/hroot in m, water contents dimensionless.


Base case unless noted: 1 m² column, land surface 50 m, water table held at 10 m by a GHB
(depth 40 m), vks = 1 m/d, thtr = 0.05, thts = 0.35, thti = thtr, eps = 3.5, finf =
0.01 m/d, 5 d steps. Kinematic-wave (KW) arrival 321.9 d; simulated 322.5 d.

## Silent: the run finishes normally and the answer is wrong

### P1 Stacked UZF cells need NEWTON

Three layers (35/20/0 m), water table in layer 3,
no Newton: the two upper GWF cells are dry, the top UZF cell receives nothing:
INFILTRATION = 0 (not even rejected), recharge 0, all budgets 0 %. With NEWTON: arrival
322.5 d. The single-cell column ran identically (322.5 d) with `icelltype=0` or
`iconvert=0` and no Newton, so the need shows up only with dry cells. The template
hillslope without Newton failed to converge (loud). Use NEWTON + MODERATE/BICGSTAB.

### P2 UZF uses `vks`, not NPF `k`

vks = 1, k = 10: 322.5 d; vks = 10, k = 1: 167.9 d (KW
166.7). Copying the aquifer K into vks made the front 48 % early. `finf > vks` is
rejected (P7).

### P3 Brooks-Corey parameters set the delay

t = depth·(θ1 − thti)/finf with θ1 = thtr +
(thts − thtr)(finf/vks)^(1/eps). thts 0.45: 428.6 d (KW 429.2); eps 7: KW 621.5 d; checking
the template with eps 4 instead of 3.5 differs by 20 %. **thti > thtr drains the initial
water at once:** thti = 0.15 gave 0.021 m/d at the water table in the FIRST step (2 × finf),
so a "50 % of finf" arrival time read 5 d. Give thti deliberately (thtr = dry start,
`theta_eq(finf)` = equilibrium). A Brooks-Corey pore-size index λ is not eps: Burdine eps = (2 + 3λ)/λ
(λ 0.5 → 7). bench3 EPK04 haiku_agent kept the template's eps 3.5: arrival 24.5 vs 39.7 d. `check_uzf --kw`
compares its FINF, VKS, THTR, THTS, EPS (and --thti) with the land cells of the model and FAILs naming the
one that differs ("EPS model 3.5 vs --kw 7"); with the intended eps 7 the KW arrival is 39.7 d.

### P4 STO `sy` must equal thts − thtr

Closed column (no GHB outflow), 1000 d: sy = 0.30
→ water table 40.98 m (hand calculation 40.89); sy = 0.25 → 49.58 m (+8.6, reached land
surface and rejected); sy = 0.40 → 31.28 m (−9.7). sy = 0.2 failed to converge without
Newton; with Newton it ran and rejected 20 % (sy 0.1: 60 %). The check WARNs at ±0.005 in a
transient model (INFO if every period is steady: sy has no effect there). It is not a FAIL: problems
often state sy and the soil water contents separately (bench3 HPK08, MHT04: sy 0.25 / 0.20 vs
thts − thtr 0.30 / 0.27, answers correct); then use the stated values and report the mismatch.
UZF landflag cells in CHD (or inactive) cells receive no infiltration: the check leaves them out of
"applied infiltration reached UZF" and lists them in an INFO line (bench3 HPK08: 120 CHD columns, 1.6 %).

### P5 `landflag = 1` only in the top cell of a column

landflag = 1 and finf on all three
stacked cells (Newton): INFILTRATION 18 vs 6 m³ applied once, 12 m³ vanish; the GWF budget
is 0 %, only the UZF table shows 100 %. The check reads that table.

### P6 `ivertcon` in flopy is a 0-based ifno; −1 means none

flopy adds 1 to ifno and
ivertcon. `ivertcon=0` is written as 1: in a 1-cell model that is a self-reference, and
recharge was 0 for 600 d (UZF table 200 %, GWF budget clean). Leaving ivertcon = none on
stacked cells (written 0) dumps water into the GWF cell at the bottom of layer 1: arrival
121.6 d instead of 322.5, with a perched head of 10.33 m in layer 1. 1-based values
shift by one (loud, P18).

### P7 finf is m/d

finf = 10 (mm/d typed as m/d): INFILTRATION 10, REJ-INF −9, 1 m/d
(= vks) reached the water table after 14 d, Normal termination. The check warns
above 0.1 m/d.

### P8 `surfdep` controls rejection near land surface

Water table 0.1 m deep: surfdep 0.05
→ 0 % rejected, 0.5 → 100 %. At depth = surfdep, 50 % was rejected (0.5/0.5, 1/1 and 2/2 m);
deeper, none. Hillslope (plain DRN): surfdep 0.2 → seepage 0.086 m³/d, rejected 0.155 m³/d;
surfdep 0.5 → 0.055 and 0.196. With `simulate_gwseep` and the head 0.5 m above land
surface, GWD was 104.8 m³/d at surfdep 0.05 and 10.0 at 1.0. Keep surfdep small
(0.1–0.5 m) and say it.

### P9 ET needs the right keywords

Water table 3 m deep, extdp 5 m, PET 0.005, finf 0.004 m/d,
365 d (template `et`): `simulate_et unsat_etwc square_gwet` → UZET 1.004 + GWET 0.821 = 1.825
m³ = PET·t exactly. `linear_gwet` → GWET 0.472. **`simulate_et` with no GWET keyword → GWET
0, total ET −57 %.** No `simulate_et` → PET ignored, ET 0. `linear_gwet` WITHOUT
`simulate_et` still simulated groundwater ET (0.00225 m/d) but no UZ ET. `simulate_et` alone
gave the same numbers as `unsat_etwc`. extdp = 0 → no ET at all. PET typed as 5 (mm/d)
→ GWET 1824 m³ in a year from 1 m² (the GHB supplied it).

### P10 `extwc` above the wet water content switches UZ ET off

Steady finf 0.05 (θ =
0.178), PET 0.01: extwc 0.10 → UZET = PET (1.0 m³ in 100 d); extwc 0.20 → 0. A draining
profile with finf = 0 lost 7.83 of 10 m³ to the water table and UZET was 0 at extwc 0.15.

### P11 A steady-state period does not fill the unsaturated zone

In a steady-state period
UZF passes finf straight to the water table (UZF-GWRCH = finf at t = 1 d). The following
transient period restarts from thti: recharge dropped to 0 and came back 322.5 d later
(a pure transient run: 321.8 d). finf 0.01 → 0.02 after the steady period arrived after
197.5 d (KW from a dry profile 196.2) instead of 70.5 d. `thti = theta_eq(0.01)` → 72.5 d.
The check warns about steady-then-transient with thti = thtr.

### P12 The water table can rise above land surface with no outlet

Hillslope with UZF
only: 11 of 39 columns had heads above land surface (up to +0.06 m), 69 % of finf
rejected, Normal termination. Add DRN at land surface (template) or `simulate_gwseep`; the check FAILs
heads above top when neither is present.

### P13 UZT: each UZF cell is one well-mixed reservoir, and solute rides the wetting front

Step C = 1 in the template `uzt` mode: C in the recharge reached 0.5 at 1072.5 d, the
water front at 1076.3 d (KW 1079.8), NOT at the plug-flow time θ1·depth/finf = 2142 d
(residual water holds no solute). A 100 d pulse through a single 40 m UZF cell peaked at
C = 0.31 with a long tail; through 10 stacked cells at 0.63 (plug flow: 1.0). Stack cells.

### P14 RCH and UZF add up

RCH 0.01 on the UZF cell: GHB outflow 0.02 m³/d, recharge
doubled. The check FAILs on any RCH package unless `--allow-rch`.

### P15 Budget names: `INFILTRATION` is the applied finf, not recharge

Recharge to the
water table is GWF `UZF-GWRCH` (= −UZF `GWF`); actual infiltration = INFILTRATION +
REJ-INF (negative). Template column over 1500 d: INFILTRATION 3.0 m³, UZF-GWRCH 0.854 m³
(the rest is in UZ storage): reading INFILTRATION as recharge is 3.5 × too high. Net
recharge = UZF-GWRCH − UZF-GWET − UZF-GWD (GWET, GWD are only in the GWF budget; UZET
only in the UZF budget).

### P16 `ntrailwaves` too small changes the answer

40 periods of random finf (0–0.05 m/d):
recharge 3.576 m³ with 20/200 trailing waves/wave sets, 3.616 with the default 7/40
(+1.1 %), 5.213 with ntrailwaves 2 (+46 %), all mass-balanced. nwavesets 5 or 10 (with 7
waves) matched 40 exactly; too few wave sets was loud (P18), not silent. Keep ≥ 7/40.

### P17 The UZF budget table in gwf.lst reads 200 % on steps with ~zero flow

(rates of
1e-11). Judge it only on steps with flow (the check skips steps below 1e-6 of the maximum).

## Loud: MF6 stops with an error (the check prints the ERROR REPORT)

### P18 Input limits

surfdep = 0 → "SURFDEP ... must be greater than 0"; thti < thtr →
"THTI ... must be greater than or equal to THTR AND less than THTS"; thts ≤ thtr → "THTS
... must be greater than THTR"; vks = 0 → "VKS ... must be greater than 0"; eps 2 or 20 →
"EPSILON ... must be between 3.5 and 14.0"; ntrailwaves 1 → "NTRAILWAVES must be greater
than 1"; ntrailwaves 2 / nwavesets 3 with 40 changing periods → "UZF variable NWAVESETS
needs to be increased"; 1-based ivertcon from flopy → "IVERTCON for uzf cell 2 must be 0 or
less than NUZFCELLS (specified value is 4)".

### P19 Crashes with NO ERROR REPORT

finf < 0 → `forrtl: error (65): floating invalid`,
exit code 134; mfsim.lst just stops. flopy returns success = False; the message is only
in the run buffer. Print `buff` (template) and do not look for an ERROR REPORT.

### P20 `unsat_etae` crashes when θ falls to extwc

(`forrtl: error (72): floating
overflow`): a draining profile (thti 0.3, finf 0) and pet ≤ finf with extwc 0.15 > θ 0.13
all crashed; with extwc 0.05 it ran (UZET 0.18 of 0.2 m³). It also uses extwc (extwc 0.13 vs
θ 0.1305: UZET 0.022). hroot > 0 → UZET 5 % of PET, silently. Prefer `unsat_etwc`.

### P21 Convergence failures

hillslope without NEWTON; sy far below thts − thtr without
NEWTON (P4). Tighten `inner_dvclose` with `outer_dvclose` (gwf-builder P13).

## Choosing UZF vs RCH, ET and seepage options (full notes)

- "recharge 300 mm/yr" with a thin or unknown vadose zone where only heads matter: plain RCH
  (gwf-builder). UZF adds only the delay, ET partitioning and rejection.
- Delayed recharge / thick unsaturated zone: one UZF cell per layer above the water table,
  `landflag=1` only in the top cell, `ivertcon` chained, NEWTON (P1, P5, P6); check with `--kw`.
- Soil "hydraulic conductivity", "porosity", "residual/field water content": `vks` (vertical K
  of the soil), `thts` (≈ porosity), `thtr`, `thti`, `eps` 3.5–14 (P2, P3); STO `sy` = thts − thtr (P4).
- ET from the soil / root zone: `simulate_et` + `unsat_etwc`; `pet`, `extdp`, `extwc` < wet θ
  (P9, P10); `unsat_etae` is fragile (P20).
- ET from the water table / phreatophytes: add `square_gwet` (full PET down to `extdp`) or
  `linear_gwet` (MF-2005 linear decrease); without one of them groundwater ET is zero (P9).
- Infiltration excess: UZF `REJ-INF` (finf > vks or water table within `surfdep` of land
  surface; P7, P8); it leaves the model unless routed with MVR.
- Seepage at land surface: DRN at land surface (`elev = top`, `auxdepthname` scaling over
  `surfdep`), MF6's recommended option; `simulate_gwseep` works but is not recommended (P12).
- Solute through the vadose zone: GWT + UZT (`flow_package_name` = UZF pname), same simulation
  as GWF; UZT cells are mixed tanks, so stack UZF cells (P13).
- Long-term average / equilibrium: transient UZF with `thti = theta_eq(finf)` (template), not a
  steady-state spin-up period (P11).

## Sizing and check notes

- Estimate the arrival with the KW formula (`kinematic_arrival()` in the template) and run past
  it with steps of a few % of it (template: 1500 d, 5 d steps, for a 1080 d arrival; error 0.3 %).
  One UZF cell per GWF layer above the deepest water table; for UZT stack several cells
  (template: 10 × 5 m; P13).
- Direct check_uzf.py calls (check_all.py runs the base checks and lists these as options):
  ```bash
  python scripts/check_uzf.py WS --kw 0.002 1.0 0.05 0.35 3.5 42.5          # FINF VKS THTR THTS EPS DEPTH [--thti]
  python scripts/check_uzf.py WS --et 0.005                                  # expect UZET + GWET = PET
  python scripts/check_uzf.py WS --expect-seep                               # hillslope
  python scripts/check_uzf.py WS --kw ... --gwt gwt --cinf 1.0               # UZT solute arrival
  ```
- The base checks (termination, GWF and UZF budget tables, the UZF water balance
  applied = rejected + ΔS + GWRCH + UZET, applied finf reached UZF, landflag/ivertcon/sy/
  ntrailwaves/RCH structure, heads above land surface) always run.
- `check_all.py` passes `--allow-dry` to check_gwf.py automatically when the model has UZF:
  the GWF cells above the water table are dry by design (thick vadose zone, Newton), and
  check_uzf.py checks that zone instead. check_uzf.py reads DIS grids only.
- Budget terms (P15): recharge to the water table is GWF `UZF-GWRCH` (= −UZF `GWF`);
  `INFILTRATION` is the applied finf; actual infiltration = INFILTRATION + REJ-INF; UZET is only
  in the UZF budget, GWET and GWD only in the GWF budget. `mf6_read.uzf_recharge()` returns
  them as positive magnitudes: gwrch, infiltration, rejected, actual_infiltration, uzet, gwet,
  gwd, net_recharge (= gwrch − gwet − gwd), uz_storage_increase.

### P22 With ET on, give EXTDP to every stacked UZF cell

Step 2b MPK09 (Haiku v2.6.2): UZF period data only for the land-surface cell (as the v2.6.2 template wrote it): the 27 stacked cells below had EXTDP = 0 and ET was drawn from the top 0.5 m instead of the 1.5 m root zone: less ET, more recharge, load 1158 vs 960 kg/ha. v2.7: the template writes period data for every UZF cell; check_uzf WARNs stacked cells inside the land cell's extinction depth with EXTDP = 0 when SIMULATE_ET is on.

