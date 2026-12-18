# CSUB builder: details

Evidence for every pitfall in SKILL.md §2 (same numbers), plus longer notes. All tested on
MF6 6.8.1 / flopy 3.11.0.

**Test setup behind the numbers below unless stated ("column"):** 1 row × 2 columns of 10 × 10 m,
one layer from 0 to −50 m, K = 1000 m/d; column 1 is a CHD cell that drives column 2 (the CSUB cell,
which follows its head at once); strt 10 m (confined, head above the top); transient from the
start; the head goes 10 → 5 m linearly over 100 one-day periods (or in one step where stated);
CSUB `cg_ske_cr` 1e-5 1/m, `cg_theta` 0.3, sgm/sgs 1.7/2.0, no sig0. MF6 then reports an effective
stress at the cell BOTTOM of 40 → 45 m and uses 15 → 20 m at the cell CENTRE. Linear hand value of the
coarse compaction: Ss·b·Δh = 1e-5·50·5 = 2.5e-3 m.
Interbed tests: one no-delay bed 10 m, Ssv 1e-4, Sse 1e-6 1/m, θ 0.4, cg 0 (hand: inelastic
5.0e-3 m, elastic 5.0e-5 m). Delay tests: one bed 2 m, Ssv 1e-4, Sse 1e-6, kv 1e-6 m/d (cv 0.01 m²/d,
drainage length 1 m), HEAD_BASED, head step 10 → 5 m, 400 d in 120 steps × 1.04, `outer_dvclose`
1e-6; compared with Terzaghi as RMSE of U(t).

**Template:** `reference/csub_template.py`, four modes, each passing `scripts/check_csub.py`:

| mode | setup | check | verified |
|---|---|---|---|
| coarse | 47 × 47 graded grid, 1 confined layer −100…−150 m, sig0 200 m, Ske 2e-5, 10 d at −2000 m³/d | `--stress-path`; check_gwf `--theis -2000 500 1.068e-3 0 100 200 400 --tmin 0.5` | 0.46 %; Theis NRMSE 0.18 %; subsidence 4.603 mm |
| nodelay | 3 layers (aquifer / aquitard / aquifer), no-delay beds in every cell, L1 bed pcs0 +1 m, 30 d at −3000 m³/d from L3 | `--stress-path` | 0.23 % coarse, 0.23 % interbeds; 57.72 mm |
| delay | column-style, one delay system 4 m × rnb 5, Ssv 1e-3, kv 1e-5 (cv 0.01 m²/d, H 2 m), HEAD_BASED, step 0 → −5 m, 1200 d | `--terzaghi 1e-5 1e-3 4 5 5` | RMSE(U) 0.0064; U(80 d) 0.5001 vs 0.5042; 101.4 mm |
| subsidence | 25 × 25 grid, 3 layers, COMPRESSION_INDICES, delay (kv 1e-6) + no-delay beds + coarse, 5 yr pumping then 1 yr recovery | `--stress-path` | 1.29 % coarse, 0.56 % interbeds; max 22.16 mm, 17.84 mm left after recovery |

`scripts/selftest.py` runs them all plus three negative controls (ndelaycells 3: RMSE 0.0785;
Terzaghi given the total clay thickness 20 m as one bed: 0.487; kv in m/s: 0.657) in ~45 s.
Reader functions and their tests: `tools_csub.py` (`python tools_csub.py --test --exe .bin/mf6`, 50 checks).

**Units:** m and DAYS. Ss (cg_ske_cr, ssv, sse) in 1/m; Cc/Cr dimensionless; kv in m/d; pcs0,
sig0 and all stresses in METERS OF WATER; gammaw 9806.65 N/m³ and beta 4.6512e-10 1/Pa (SI).
Compaction and z-displacement: + = downward (thinner / land surface lower).

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 pcs0 is an OFFSET from the initial effective stress (unless SPECIFIED_INITIAL_*), and its sign flips under HEAD_BASED

Default (effective stress): the preconsolidation stress = initial effective stress + pcs0. Column,
no-delay bed, head 10 → 5 m:

| input | preconsolidation (obs, bottom) | compaction (m) | note |
|---|---|---|---|
| pcs0 0 | 40 | 4.309e-3 | normally consolidated |
| pcs0 +2 | 42 | 2.453e-3 | overconsolidated by 2 m (hand 2.458e-3) |
| pcs0 17 (an absolute value typed as offset) | 57 | **4.31e-5** | never reaches it: elastic only, 100× too little |
| SPECIFIED_INITIAL_PRECONSOLIDATION_STRESS, pcs0 17 or 2 | 40 | 4.309e-3 | below σ'0 = 40: **raised to σ'0 silently** (normally consolidated) |
| HEAD_BASED, pcs0 −2 | head 2 m below | 3.020e-3 | overconsolidated (hand 3.020e-3) |
| HEAD_BASED, pcs0 +2 | — | 5.000e-3 | **+66 %**: a positive head offset is normally consolidated |

The absolute value is compared with the stress at the cell BOTTOM (what `estress-cell` reports),
not the centre. Under HEAD_BASED any positive pcs0 equals 0 (bench3 MSP02, "overconsolidated by 7 m":
pcs0 +7 and 0 agree to 10 digits, subsidence +21 % / +104 %; −7 matches the reference), so check_csub
FAILs a positive pcs0 under HEAD_BASED. It WARNs: offset > 0.5·σ'0, absolute pcs0 < σ'0.

### P2 Without HEAD_BASED, specific storage is not constant: Ss = Ss0·σ'0/σ' at the cell centre, evaluated at the END of each step

MF6 converts the given Ss to a compression index at the initial effective stress. Column (σ'
centre 15 → 20 m): HEAD_BASED 2.500e-3 m (= Ss·b·Δh exactly); effective stress in 100 steps
2.154e-3 (**−14 %**; continuous hand value Ss0·σ'0·b·ln(σ'/σ'0) = 2.158e-3); in 10 steps 2.127e-3; in
ONE step 1.875e-3 (**−25 %**; Ss taken at σ' = 20). `effective_stress_lag` in one step: 2.500e-3.
Deep cells hardly differ: with sig0 = 200 m, 2.471e-3 (−1.2 %). Delay bed at shallow depth: U(400 d)
0.861 instead of 1.0, Terzaghi RMSE 0.082 (HEAD_BASED 0.0085; effective stress + sig0 500: 0.0099).
After recovery the implicit steps leave a residual: subsidence mode coarse compaction −1.06e-5 m
(1.3 % of the 8.15e-4 m peak) with the head back within 2e-5 m of the start. `--stress-path` FAILs the one-step
shallow case (13.1 %). Use HEAD_BASED for "constant Ss" / MODFLOW-2005 SUB comparisons, the default
(with the real overburden, P14) for stress-dependent compressibility, and small steps.

### P3 COMPRESSION_INDICES turns ssv/sse/cg_ske_cr into dimensionless Cc/Cr

With the option, compaction = b·C/(1+e0)·log10(σ'1/σ'0), e0 = θ/(1−θ), σ' at the cell centre:
Cc 0.3, θ 0.4, b 10 m → 0.22456 m (hand 0.22489); coarse Cr 0.01 over 40 m → 0.034932 (hand 0.034983).
Mixing up the units: Ss values (1e-4, 1e-6, 1e-5) with the option → 1.10e-4 m instead of 0.2595 m
(**2400× too little**); Cc/Cr (0.3, 0.03, 0.01) without the option (read as Ss) → **14.65 m** in a 50 m
cell (56×, strain 29 %, no error). COMPRESSION_INDICES + HEAD_BASED runs without an error: 7.38 m
(**28×**). check_csub FAILs strain > 5 % and the HEAD_BASED + indices combination.

### P4 packagedata order is ssv_cc (INELASTIC) BEFORE sse_cr (elastic)

`(icsubno, cellid, cdelay, pcs0, thick_frac, rnb, ssv_cc, sse_cr, theta, kv, h0[, boundname])`.
Swapped (1e-6, 1e-4) on a normally consolidated bed: 5.0e-5 instead of 5.0e-3 m (**100× too little**).
MF6 does not check ssv ≥ sse.

### P5 CSUB also stores water compressibility (θ·β·γw); it is storage, not compaction

With CSUB, STO ss must be 0 (P19) and CSUB adds CSUB-WATERCOMP = θ·β·γw·b per unit head
(θ 0.3: 1.37e-6 1/m, 14 % of Ske 1e-5). Column: WATERCOMP 0.0342 m³ vs skeletal 0.25 m³ (hand
0.3·4.6512e-10·9806.65·50·5·100 = 0.03421). It is not in the compaction files. The aquifer storage
coefficient for Theis is S = (Ske + θβγw)·b: coarse mode with 1.068e-3 → NRMSE 0.18 %; with Ske·b
alone (1.0e-3) → 1.00 % (s(96 m) 2.2626 vs 2.2402 m).

### P6 cg_ske_cr applies to every cell; the coarse-grained thickness is the cell minus the interbeds

Coarse thickness = cell thickness − Σ interbed thickness (thick × rnb for delay beds, thick for
no-delay). Column with a 10 m no-delay bed: coarse 2.0e-3 m = 1e-5·40·5. Delay mode (50 m cell,
4 m × rnb 5): CSUB-CGELASTIC 0.15 m³ = 1e-5·30·5·100. Aquitards and CHD columns get cg_ske_cr too
unless you give an array (the delay template sets 0 in the CHD column).

### P7 flopy writes cg_ske_cr = 1e-5 and cg_theta = 0.2 when you omit them

Omitted: `CONSTANT 1.0E-05` and `CONSTANT 0.2` in the file; the column compacted 1.875e-3 m in one
step with no coarse storage asked for. Under COMPRESSION_INDICES the same default is Cr = 1e-5:
coarse compaction 3.5e-5 m instead of 0.035 m with Cr 0.01. check_csub WARNs when both are exactly
the defaults everywhere. cg_ske_cr = 0 gives exactly 0.

### P8 thick_frac is a thickness unless CELL_FRACTION; rnb does nothing for no-delay beds

thick_frac 0.2 (meant as 20 % of 50 m) without CELL_FRACTION → a 0.2 m bed: 1.0e-4 instead of 5.0e-3 m
(**50×**). With CELL_FRACTION 0.2 → 10 m, 5.0e-3 m. rnb 3 on a 10 m no-delay bed: 5.0e-3 m (not
1.5e-2): put the total no-delay thickness in thick_frac.

### P9 Delay beds: thick_frac is ONE bed, drained at top and bottom (H = thick/2); rnb multiplies the compaction only

Column delay bed 2 m: Terzaghi with H = 1 m, RMSE 0.0085; judged with H = 2 m: 0.245. rnb 5 →
compaction 5.0e-3 m (5×), same timing (RMSE 0.0085). Five 2 m beds entered as one 10 m bed (rnb 1):
U(400 d) = 0.444 instead of 1.0 (Tv 25× smaller). The selftest negative control (template, 20 m as
one bed) gives RMSE 0.487 → FAIL. Enter the thickness of a typical single bed and rnb = total/thick.

### P10 Delay-bed h0 is an OFFSET from the aquifer head (unless SPECIFIED_INITIAL_DELAY_HEAD)

h0 = 10 (the aquifer head typed as an absolute value) starts the bed 10 m ABOVE the aquifer head
(delay-head obs 19.67 m at the mid cell after one step). Effective stress: runs, compaction at 400 d
8.901e-4 vs 8.609e-4 m with h0 0 (+3.4 %), early +3.5 %. HEAD_BASED: convergence failure at 3.2 d
(P20). `elastic_inelastic_smoothing` lets it run, but the option itself changes the answer: 9.293e-4
vs 9.999e-4 m at 400 d (−7 %) for h0 0. With SPECIFIED_INITIAL_DELAY_HEAD and h0 = 10: identical to
the offset 0 run (RMSE 0.0085). check_csub WARNs nonzero relative h0.

### P11 ndelaycells and time steps set the delay-bed accuracy

Column vs Terzaghi, RMSE(U): ndelaycells 3 → 0.078, 5 → 0.040, 19 (default) → 0.0085, 51 → 0.0061.
Steps (19 cells): 10 uniform 40 d steps → 0.056 (U(40 d) 0.575 vs 0.698), 20 → 0.033, 40 → 0.020,
120 × 1.04 (first step 0.15 d) → 0.0085. Template: RMSE 0.0064; with ndelaycells 3: 0.0785 → FAIL.
Even ndelaycells stops MF6 (P21). Keep Tv of the first step (cv·Δt1/H²) below ~0.05 (check WARN).

### P12 Water-table cells: compaction has the WRONG sign; sgm/sgs matter only for the water table

Two layers (0/−20/−70 m), water table in layer 1 falls −5 → −10 m: layer 1 (water-table cell)
compaction **−6.92e-4 m** (expansion; rising water table: +9.54e-4), HEAD_BASED likewise −6.75e-4. The
saturated layer below behaves: σ' +3.465 m = 0.7 × 4.95 (1 − (sgs − sgm)), compaction 1.689e-3 m;
with sgm = sgs = 2.0: +4.95 m, 2.382e-3 m (**+41 %**); HEAD_BASED ignores sgm/sgs: 2.500e-3. Confined
column, sgs 2.5: σ' 45 → 70 m at the bottom, compaction 2.295e-3 vs 2.154e-3 (through P2 only).
Only CONVERTIBLE cells (STO iconvert ≠ 0) do this. Same column, head −5 → −10 m, cg_ske_cr 1e-4:
convertible layer 1 −6.01e-3 m (HEAD_BASED −6.75e-3), confined (iconvert 0) layer 1 **+5.09e-3 m**
(HEAD_BASED +1.0e-2 = Ss·b·Δh): a confined cell with head < top compacts with the right sign.
Keep compressible material below the lowest water table or report the water-table cells;
check_csub WARNs any convertible cell with head < top that compacts.

### P13 CHD cells get no compaction at all

CHD on the CSUB cell itself, 10 → 5 m: compaction 0.0 and z-displacement 0 (same head change in a
non-CHD cell: 2.5e-3 m). Interbeds in CHD cells → check FAIL; CHD cells with cg_ske_cr > 0 whose head
changes → WARN. Drive a head change through a neighbour cell (delay template).

### P14 Geostatic stress counts only model cells: add the overburden as sig0

The column has σ'bot 40 m because nothing lies above its top. sig0 200 m (m of water) on the cell:
σ'bot 240 m, compaction 2.471e-3 (−1.2 % vs linear) instead of 2.154e-3 (−14 %, P2). sig0 given on a
layer-1 cell propagates down: gstress layer 1 40 → 140, layer 2 140 → 240. The template uses
sig0 = sgs × 100 m of saturated overburden (water table at land surface).

### P15 Units: gammaw/beta are SI; kv is in m/d

Feet model with the SI defaults: water compressibility 0.03421 vs 0.01044 m³ with English values
(62.48, 2.227e-8): **3.28× too much** (check WARNs non-metre length units with SI gammaw). kv typed in
m/s (1.157e-11 for 1e-6 m/d): convergence failure at 1.5 d with `outer_dvclose` ≤ 1e-4 (P20); with
1e-3 it runs and U(400 d) = 0.00086 instead of 1.0. kv × 86400 (m/d typed as m/s converted the wrong
way): fully consolidated in the first step. Selftest negative control: `--terzaghi` with kv in m/s → RMSE 0.657.

### P16 Start with a steady-state period: a transient first period takes the initial stress from strt

strt 1.0 (flopy's default) with the CHD at 10 m, first period transient: compaction −4.5e-3 m after
period 1 (the cell "swells" while rising to 10 m), −2.0e-3 m at the end instead of +2.5e-3. With a
1-day steady first period: 0 then 2.5e-3 m (pcs0/h0 offsets then refer to the steady state). check_csub
WARNs a transient first period.

### P17 Reading the output: compaction is only in the CSUB files; stresses are reported at the cell bottom

- Save `compaction_filerecord` (+ interbed, coarse, inelastic, elastic, zdisplacement). Records
  `CSUB-COMPACTION`, `CSUB-INTERBED`, `CSUB-COARSE`, `CSUB-INELASTIC`, `CSUB-ELASTIC`, `CSUB-ZDISPLACE`
  (HeadFile, precision double). Compaction is cumulative, per cell, + = compaction.
- Land subsidence = `CSUB-ZDISPLACE` of layer 1 = column sum of compaction: 0.0035 = 0.001 +
  0.0025 m (two layers). `land_subsidence()` in tools_csub.py.
- Per-interbed values exist only as OBS. flopy interbed ids are 0-based and flopy adds 1: with two
  beds in one cell (10 m and 2 m), `(0,)` read 5.0e-3 (bed 1) and `(1,)` 1.0e-3 (bed 2).
- `estress-cell` / `gstress-cell` / `preconstress-cell` are at the cell BOTTOM (40 m at h = 10 in the
  column) while the Ss scaling uses the centre (15 m): σ'c = σ'bot − (sat. thickness/2)(sgs − 1).
- Budget: CSUB-CGELASTIC + CSUB-ELASTIC + CSUB-INELASTIC volume = Σ area × compaction exactly
  (template runs: rel. 1e-13 to 1e-16); + (IN) = water released by compaction.

### P18 Budget closure: ~zero-flow steps print 200 %, and outer_dvclose alone leaves an imbalance

Subsidence mode variant (kv 1e-4, 5-year recovery; heads recover in ~50 d, then flows ~1e-3 m³/d)
with `outer_dvclose` 1e-6 only: 0.078 m³/d imbalance through the recovery period (printed 199.4 % on
8.9e-3 m³/d steps; 2.61 % against 1e-3 of the peak inflow). `outer_dvclose` 1e-7: 0.26 %;
`rcloserecord=[1e-4, "strict"]`: 0.042 %. check_csub judges each step's IN − OUT against
max(step inflow, 1e-3 × peak inflow); check_gwf (inside check_all) judges the printed percentage
(19.3 % FAIL on that variant), so the template recovers for 1 year with slower delay beds (kv 1e-6):
printed max 0.06 %, both checks PASS.

## Loud pitfalls (MF6 or flopy stops)

### P19 STO ss must be 0 in every cell when CSUB is used

STO ss 1e-5 + CSUB: "Specific storage values in the storage (STO) package must be zero in all active
cells when using the CSUB package." flopy's STO default ss is 1e-5, so omitting ss also stops MF6.
Put all skeletal storage in CSUB (P5).

### P20 CSUB convergence failures

`outer_dvclose` 1e-8 with a delay bed: "PACKAGE (1_GWF-CSUB-(1)-head) CAUSED CONVERGENCE FAILURE" in
step 1 (the package dvmax stalls at 1.35e-8 for 500 outer iterations); 1e-7 ran with 120 geometric
steps but failed with 400 uniform ones; 1e-6 always ran. kv in m/s (P15) and h0 +10 m under HEAD_BASED
(P10, at 3.2 d) also end this way. Use `outer_dvclose` 1e-6 with `rcloserecord` (P18).

### P21 Input limits

- thick_frac > cell thickness: "THICK (60.0) MUST BE greater than or equal to 0 and less than or equal to than 50.0".
- CELL_FRACTION with 10: "FRAC MUST BE greater than 0 and less than or equal to 1".
- delay rnb < 1: "RNB (.5) must be greater than or equal to 1"; delay kv 0: "KV must be greater than 0".
- ndelaycells 4: "NDELAYCELLS (4) must be an odd number when using the effective stress formulation"
  (also raised under HEAD_BASED).

### P22 Observation and flopy input errors

- `interbed-compaction` (and other interbed types) reject boundnames: "BOUNDNAME ('IB_L1') not allowed
  for CSUB observation type 'INTERBED-COMPACTION'". Use the 0-based icsubno (P17).
- `delay-head` needs two ids (icsubno, delay cell): one id → "BOUNDNAME ('') not allowed ... 'DELAY-HEAD' idcellno".
- There is no `preconstress` type: "Observation type not found: PRECONSTRESS"; use `preconstress-cell`
  (no-delay) or `delay-preconstress`. Valid types (from the 6.8.1 binary): csub, inelastic-csub,
  elastic-csub, coarse-csub, csub-cell, wcomp-csub-cell, sk, ske, sk-cell, ske-cell, estress-cell,
  gstress-cell, interbed-compaction(-pct), inelastic-compaction(-cell), elastic-compaction(-cell),
  coarse-compaction, compaction-cell, thickness(-cell), coarse-thickness, theta(-cell), coarse-theta,
  preconstress-cell, delay-preconstress, delay-head, delay-gstress, delay-estress, delay-compaction,
  delay-thickness, delay-theta, delay-flowtop, delay-flowbot.
- A boundname in packagedata without `boundnames=True`: flopy MFDataException "could not assign tuple
  of length 12 to structure with 11 fields".

## Notes

**Hand formulas used by `--stress-path`** (confined cells; stresses in m of water):
geostatic at a cell bottom σ = Σ over the cell and the cells above of [sgm·(unsaturated thickness) +
sgs·(saturated thickness) + sig0]; σ'bot = σ − (h − bot); σ'c = σ'bot − (saturated thickness/2)(sgs − 1).
Coarse: HEAD_BASED Ske·b·(h0 − h); Ss given: Ske0·σ'c0·b·ln(σ'c/σ'c0); indices: b·Cr/(1+e0)·log10(σ'c/σ'c0).
No-delay beds: the same per piece, elastic below and inelastic above the preconsolidation stress
(raised as σ' passes it). Verified on the column: pcs0 +2 → 2.4345e-3 vs hand 2.4378e-3.

**Terzaghi:** U(Tv) = 1 − Σ 2/M² exp(−M² Tv), M = π(2m+1)/2, Tv = cv·t/H², cv = kv/Ssv (Sse for an
overconsolidated bed that stays elastic), H = thick/2, ultimate = rnb·thick·Ssv·Δh. U(0.197) = 0.5,
U(0.848) = 0.9.

**check_gwf on a CSUB model:** storage is booked as CSUB-* terms (CSUB-CGELASTIC, CSUB-ELASTIC,
CSUB-INELASTIC, CSUB-WATERCOMP); check_gwf counts them as storage, so `--expect transient` passes
(before 2026-09-30 it FAILed every CSUB model with "max |STO| = 0").
The drawdown checks (`--theis`) work with S = (Ske + θβγw)·b.
