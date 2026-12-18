# GWE builder: details

Evidence for every pitfall in SKILL.md §2. Tested on MF6 6.6.2 and re-verified on
MF6 6.8.1 / flopy 3.11.0 unless marked "mf6io rule".

The template `reference/gwe_template.py` is a verified GWF + GWE model with six modes
(`chd_aux`, `ctp`, `ic_zone`, `well`, `esl`, `conduction`); each passes
`scripts/check_gwe.py` with an analytical comparison.

**Units, settled by experiment:** GWE rates use MODEL time units. With
`time_units="DAYS"`, write KTW/KTS in J/d/m/°C (W/m/°C × 86400) and ESL `senerrate` in
J/d (W × 86400). ρ in kg/m³, c in J/kg/°C, T in °C. See P1.

## Silent pitfalls (the run finishes normally and the answer is wrong)

### P1 Thermal conductivity and ESL are per model time unit, not per second

Tested (no flow, CTP step 10 → 25 °C, 365 d, κ = 0.0624 m²/d): KTW = 0.58, KTS = 2.5
(W values) gave T(5 m) = 10.000 °C vs erfc 16.884 (profile NRMSE 13.9 %); × 86400 gave
16.878 (NRMSE 0.01 %). In a flowing case (v = 2.68 m/d, α_L = 0.5 m) the same mistake is
invisible (t50 = 39.8 d either way), so it hides until flow is slow. ESL 100 W entered
as 100: 1.0e4 J stored in 100 d instead of 8.64e8 J (ΔT_max 1e-4 vs 6.96 °C). The old
`src/agent/build_gwe.py` (~l.343) passes W directly: wrong.

### P2 Every inflow package needs aux TEMPERATURE and an SSM entry, ambient too

Unlisted sources enter at 0 °C (mf6io SSM default). Tested: a 25 °C WEL left out of SSM
made a 7.10 °C cold plume in a 10 °C aquifer (correct: 14.35 °C). A 25 °C CHD inflow
left out cooled the domain to 0 °C. RCH 1 mm/d without aux/SSM pulled T to 9.899 °C,
below ambient. Detect: `--mix X` FAILs (the boundary entered at 0 °C).

### P3 Set GWE IC `strt` explicitly

MF6 itself has no default (STRT is required), but flopy's `ModflowGweic(strt=0.0)`
default writes `CONSTANT 0.0`. Tested: strt omitted → T ≈ 0 °C (min 0.0006) ahead of the
front after 100 d instead of 10 °C.

### P4 `heat_capacity_solid` is J/kg/°C and `density_solid` is GRAIN density

Tested: c_s = 0.88 (kJ) → R = 1.002, t50 = 15.0 d instead of 39.8 d (2.7× early). Bulk
density 1988 in place of grain 2650 → R = 2.25, t50 = 33.6 d (16 % early).

### P5 Heat moves at v/R, not v

R = 1 + (1−n)ρ_s c_s / (n ρ_w c_w) (2.67 here). Tested: t50 at 39.75 m = 39.8 d vs
x·R/v = 39.7 d vs x/v = 14.9 d. Ogata-Banks with v/R, D_h/R fits to 1.7 % NRMSE;
without R, 44.7 %. D_h = α_L v + k_bulk/(n ρ_w c_w), k_bulk = n·KTW + (1−n)·KTS. Use v/R
for arrival times and run length.

### P6 Omitting KTS makes the solid non-conducting

Tested (conduction case): T(2.5 m) = 10.19 °C instead of 17.18 °C, no warning. Always
give both KTW and KTS.

### P7 Omitting ADV with flow is not an error

Tested: chd_aux with no ADV → T_max = 375 °C from a 25 °C source (SSM adds heat that
never advects away).

### P8 GWE DIS must equal GWF DIS; MF6 does not check it in one simulation

Tested: GWE delr = 1.0 with GWF delr = 0.5 → "Normal termination", 0 % discrepancy,
T(39.75 m, 40 d) = 10.00 instead of 17.66 °C. Build both DIS from the same variables.

### P9 `ModflowGweadv` defaults to UPSTREAM

Tested: Ogata-Banks NRMSE 3.0 % vs 1.7 % with TVD (both pass `--ogata`, so it cannot
catch this); moving-block peak 18.02 vs 19.81 °C analytical (18 % of the rise low;
`--block` FAILs) vs 19.09 with TVD (7 %). Keep grid Pe = Δx/α_L ≤ ~2 and Courant
(v/R)Δt/Δx ≤ 1; halving Δx cut the TVD peak error to 4 %.

### P10 Use `printrecord=[("BUDGET","ALL")]` in both OC packages

Without it MF6 still prints the LAST step's budget (tested: 1 PERCENT DISCREPANCY per
.lst vs 400), so a bad balance in an earlier step (e.g. before a stress change) is never
checked.

### P11 The template's `xt3d_off=True` is only for 1D grid-aligned flow

mf6io: XT3D is needed for accuracy unless flow is grid-aligned or α_L = α_T. Tested (2D,
41×120, 20 m³/d 25 °C well, α_L 2, α_T 0.2 m): XT3D off vs on differs by up to 0.58 °C
(11.88 vs 11.31) beside the well, ~6 % of the rise. Drop `xt3d_off` in 2D/3D.

### P12 flopy DIS defaults `nrow=ncol=2`

Tested: nrow omitted in both DIS of the 1-row model (scalar strt, so flopy did not
complain): CHD inflow 13.15 vs 6.69 m³/d, well-mode T(50 m) = 12.22 vs 14.35 °C.
`check_gwe.py` flagged it only through the GWF budget (2.9 %) and T_min 9.74 < ambient.
Always pass nlay, nrow and ncol.

### P18 "Vertical transverse dispersivity" is CND `ath2`, not `atv`

CND has the DSP meanings (gwt-builder P12): `ath2` (vertical spreading of horizontal flow) defaults to
`ath1`, `atv` acts only on vertical flow. Tested (`tools/audit_evidence/exp_dsp_ath2.py`, same section as
gwt P12, CTP 20 °C into 10 °C water, CHD inflow at 10 °C through SSM, conduction off, monitor x = 52.5 m
because heat is retarded, R ≈ 4.7): atv = 0.1 with ath2 unset gave a rise of 3.61 °C 5 m above the source
(identical to ath2 = 1 set explicitly), ath2 = atv = 0.1 gave 0.89 °C. bench3 (`review/CHANGES.md`): the
MHT06 and HHT03 references had the same omission and moved beyond tolerance when fixed (max temperature
16.24 → 16.49 °C; max rate −5.7 %). Fix: `ath2 = atv =` the vertical value. Detect: audit rule dsp-ath2.

## Loud pitfalls (MF6 stops with an error)

### P13 IMS order

The GWE IMS object created first (even with the GWF IMS registered first) → "The GWF
model must be solved by a different IMS than the GWE model ... the IMS specified for GWF
must be listed in mfsim.nam before the IMS for GWE". mfsim.nam follows the order the
`ModflowIms` objects are CREATED: create the GWF IMS first.

### P14 SSM is mandatory when GWF has any boundary package

Even in a CTP-only model: "Flow model has boundary packages, but there is no SSM
package". flopy raises `MFDataException` for `sources=[]`. List every flow boundary (P2).

### P15 Aux name mismatch

WEL aux `TEMP`, SSM `TEMPERATURE` → "Auxiliary name cannot be found: TEMPERATURE".

### P16 EST without solid properties

"HEAT_CAPACITY_SOLID not specified in griddata block. DENSITY_SOLID not specified".
There is no default for these.

### P17 FMI needs `save_saturation=True` in GWF NPF (plus `save_flows`)

Tested without it: "Saturation not found in budget file. SAVE_SATURATION and SAVE_FLOWS
must be activated in the NPF package." The template sets it. FMI itself is exact:
tested, a 1-step steady GWF run fed a 400-step GWE run (`ModflowGwefmi` with the
`.hds`/`.cbc`); max |T_FMI − T_coupled| = 0.0 over all cells and times.

Always `run_simulation(silent=True, report=True)` and print the buffer tail on failure.

## Notes

### Typical properties (state them when assumed)

KTW 0.58, KTS 2–3 W/m/°C (× 86400 for J/d/m/°C); c_s 800–900 J/kg/°C; ρ_s 2650 kg/m³.

### Sizing

v = K·i/n, thermal front speed v/R; conduction length 2√(κt) with
κ = k_bulk/(ρc)_bulk. Run ≈ 1.5 × x·R/v for a breakthrough.

### Analytical check commands and template results

```bash
python skills_v2/gwe-builder/scripts/check_gwe.py WS --tmin T_AMB --tmax T_SRC                 # always
python skills_v2/gwe-builder/scripts/check_gwe.py WS --ogata X T_AMB T_SRC --inlet flux        # CHD/WEL+SSM inflow front
python skills_v2/gwe-builder/scripts/check_gwe.py WS --ogata X T_AMB T_SRC --x0 0.5*DELR       # CTP front (dirichlet)
python skills_v2/gwe-builder/scripts/check_gwe.py WS --erfc X T_AMB T_SRC --x0 0.5*DELR        # no-flow CTP step
python skills_v2/gwe-builder/scripts/check_gwe.py WS --block X1 X2 T_AMB T_ZONE                # initial zone
python skills_v2/gwe-builder/scripts/check_gwe.py WS --mix X     # well; pick (X - x_well)·R/v <= t_end/2
python skills_v2/gwe-builder/scripts/check_gwe.py WS --esl RATE_J_PER_D T_AMB                  # closed box + ESL
```

Template: chd_aux `--inlet flux` 1.0 % NRMSE (Dirichlet form 1.7 %); ctp `--x0 0.25`;
well `--mix 30…70` pass, `--mix 100` FAILs (front not arrived at 100 d; the check says
so).

Analytical checks read properties from the written files, so they confirm
self-consistency, not your conversion (tested: KTW/KTS in W and c_s = 1300 still pass
`--ogata`); only the unit check (W-like KTW/KTS under DAYS, KTS = 0, c_s in kJ) catches
it.
