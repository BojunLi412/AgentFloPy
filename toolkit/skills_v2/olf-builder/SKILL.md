---
name: olf-builder
description: EXPERIMENTAL. Builds MODFLOW 6 OLF overland flow as text (flopy has no OLF classes): 2D diffusive-wave sheet flow, ponding, outlet hydrographs, flood depth, OLF-GWF infiltration/exfiltration. Verified on MF6 nightly 6.9.0.dev0+67116fb; the release 6.8.1 refuses OLF. Load for surface water depth or routing on land. For runoff volume only, use uzf-builder (REJ-INF) or DRN seepage, which are verified on the release.
---

# OLF builder: EXPERIMENTAL

**Verified on MF6 nightly 6.9.0.dev0+67116fb** (`$MF6_DEVELOP`, default `/opt/agentflopy/envs/mf6-develop/mf6` from `scripts/get_mf6_develop.sh`).
All 4 modes run and match their references: plane outflow = rain·area (2e-9 %), kinematic-wave depth
0.74 %, t50 0.0015 %, ponded volume 0.009 %, coupled balance 7e-5 %. Selftest RUN level 15/15.
**The release MF6 6.8.1 (`.bin/mf6`) refuses OLF** ("OLF is still under development", exit 2; P13):
with it the input only parses. OLF is a develop-mode MF6 model, not in mf6io.pdf. Spec: 6.8.1 dfns + source.
**Units:** m and DAYS. Manning n stays in s/m^(1/3) with DFW `TIME_CONVERSION 86400`, but ZDG and CDB
ignore it: ZDG rough = n/86400, CDB width × 86400 (`tools_olf.zdg_rough`/`cdb_width`). 50 mm/h = 1.2 m/d.

## 1. Choose

| The user says | Implement as | Pitfalls |
|---|---|---|
| "how much rain runs off / does not infiltrate", volume only | **UZF REJ-INF** (uzf-builder, verified on release) | uzf P7, P8 |
| "seepage", "waterlogging", "springs" | **DRN at land surface** (uzf-builder P12) | |
| "runoff to the stream" | **UZF + MVR + SFR** (mvr-builder) | |
| "flood depth", "sheet flow", "outlet hydrograph", "ponding" | **OLF**: DIS2D + DFW + IC + STO + PCP + ZDG/CDB, nightly MF6 | P1–P4, P8–P12, P14, P17, P20–P22 |
| "infiltration from ponded water", "exfiltration" | OLF + GWF (flopy) + OLF6-GWF6, one IMS, **ATS** | P5–P7, P15, P16, P18, P19 |
| "channel", "stream reach routing" | chf-builder (same DFW/ZDG/CDB code) | |
| only a release MF6 available | say OLF cannot run; give `tools_olf.kw_*` estimates and the UZF/DRN alternatives | P13 |

## 2. Pitfalls (MF6 nightly 6.9.0.dev0+67116fb; every number from a run; details.md)

- **P1 Silent. DFW needs `TIME_CONVERSION 86400`; ZDG and CDB ignore it.** Plane: no conversion → 2.6 vs 120 m³/d; ZDG rough = n → 0.82 m³/d, 0.43 m pond; CDB width 4 → 540 vs 482 m³ (details.md P1).
- **P2 Silent. IC STRT is a stage, not a depth.** STRT 0 on the plane: depth −0.99 m, outflow 12 vs 120 m³/d at 2 h (details.md P2).
- **P3 Silent. Storage has no floor.** Dry cell + FIXED_CONDUCTANCE: depth −0.095 m, +0.095 m³ from nothing (details.md P3).
- **P4 Silent. PCP is a rate (m/d) on the full cell area, dry or wet.** PCP 120.000 = 1.2 × 100 m²; mm/h as m/d ×41.7 (details.md P4).
- **P5 Silent. Exchange CFACT for OLF is the cell AREA.** cfact 0.5 on 1 m²: 0.55 vs 1.10 m³/d (details.md P5).
- **P6 Silent. The exchange has no RBOT; the GWF top is ignored.** Pond 0.1 m: 0.60 / 1.10 / 5.10 m³/d at water table 0.5 / 1 / 5 m (details.md P6).
- **P7 Silent. Dry surface over a deeper water table: exchange 0; FIXED_CONDUCTANCE: −0.99 m³/d.** (details.md P7).
- **P8 Silent. No depression-storage or wet/dry parameter; ponding comes from BOTTOM only.** Depression: 481.963 vs 481.920 m³ (details.md P8).
- **P9 Silent. ZDG width/slope/rough are inputs.** Width 2: outlet 6.18 vs 9.37 mm; slope 0: no outflow, 0.43 m pond, no error (details.md P9).
- **P10 Silent. CDB = critical depth, width·d·√(g d), ignores n.** Matches to 5 digits with width × 86400 (details.md P10).
- **P11 Silent. DIS2D: BOTTOM = land surface; a 3-integer cellid runs.** "1 1 j 1.2": all rain on cell 1 at j m/d, 2550 vs 120 m³/d (details.md P11).
- **P14 Silent. Output is STAGE (elevation); depth = stage − BOTTOM.** Read with `olf_depth` / `HeadFile(text="STAGE")` (details.md P14).
- **P15 Silent. Exchange flows are only in the list files (`OLF-GWF_1` row).** `olf_exchange`; agrees with the heads to 2.3e-6 (details.md P15).
- **P16 Silent. An extra integer in EXCHANGEDATA shifts bedleak/cfact.** Runs; infiltration 7.56 vs 7.86 m³ (details.md P16).
- **P17 Silent. Compare kinematic-wave depth at the downstream face.** Face 0.17–0.74 %; cell center up to 12.1 % (details.md P17).
- **P19 Silent. Exchange at a GWF CHD cell is a separate FLOW-JA-FACE-CHD row.** 0.371 m³ vs CHD row 0.062; omitting it: 4.5 % balance error (details.md P19).
- **P21 Silent. Hydrograph timing needs Δt ≤ t_e/15.** t50 error 0.06 / 0.39 / 3.9 / 24 % at 20 / 40 / 120 / 360 s (t_e 11.25 min) (details.md P21).
- **P22 Silent. EVP on a dried cell keeps 3.4e-6 m³/d.** Step discrepancy −200 %, cumulative −0.39 % after 10 dry days (details.md P22).
- **P12 Loud. DIS2D arrays are read one grid row per READ.** 15 × 15 BOTTOM at 10 values/line: "end-of-file during read" (details.md P12).
- **P13 Loud. The release MF6 6.8.1 refuses OLF (exit 2, also `-m validate`).** Use the nightly; `--parse-only` for static checks (details.md P13).
- **P18 Loud. A dry surface over a water table makes the exchange stiff.** Fixed 2-min steps: floating-overflow crash at bedleak 2; ATS runs bedleak 0.5–100 (details.md P18).
- **P20 Loud. Draining a flat pond needs IMS INNER_MAXIMUM 1000.** 300: convergence failure (details.md P20).

## 3. Workflow

1. **Executable:** nightly MF6 (template and selftest default to it). If only a release build exists,
   say that OLF cannot run there (P13). Then give the kinematic-wave estimate and the alternatives above.
2. **Restate:** grid (DIS2D/DISV2D), land surface, n (s/m^(1/3)), rain (m/d) and duration, outlets
   (ZDG width/slope, CDB spill), coupling (bedleak, cfact = area, water-table depth), Δt ≤
   `kw_equilibrium_time()`/15. Everything in m and d.
3. **Copy `reference/olf_template.py`** (keep `tools_olf.py` importable). Modes: `plane`, `rising`,
   `depression` (CDB spill), `coupled` (OLF-GWF with ATS), plus `--grid disv2d`. Keep TIME_CONVERSION,
   `zdg_rough`/`cdb_width`, STRT = BOTTOM, cfact = area, row-wise arrays, OC STAGE + BUDGET ALL, IMS
   INNER_MAXIMUM 1000, ATS for coupling, and the PITFALL comments.
4. **Check:** `python skills_v2/olf-builder/scripts/check_olf.py WS [--gwf gwf]`. Not yet in check_all.
   ```bash
   --plane RAIN S0 N        # outflow = rain*area; depth vs kinematic wave at the downstream face
   --rising RAIN S0 N       # t(50 % of equilibrium outflow) vs kinematic wave
   --depression ZSPILL      # final ponded volume = volume below the spill
   --parse-only             # release build only: static checks, nothing simulated
   ```
   Selftest: `python skills_v2/olf-builder/scripts/selftest.py --require-run [--keep DIR]`.
5. **Read results** with `tools_olf.py`:
   - `olf_depth(WS, time, cell)` and `olf_stage`;
   - `olf_outflow(WS, time)` (positive out, m³/d);
   - `olf_exchange(WS, time, into="olf"|"aquifer")`;
   - `olf_volumes(WS)` (cumulative by package, including `OLF-GWF_1` and `-CHD`).

   `time="all"` gives a series. GWF heads and `budget_term` come from mf6_read.
6. **Report:** peak and final depth, outlet hydrograph and time to equilibrium, ponded volume,
   infiltration/exfiltration, the water balance, the checks, and that OLF is EXPERIMENTAL
   (nightly MF6 only).

## 4. Hand-offs

- Aquifer (heads, wells, boundaries): gwf-builder. Vadose delay, rejected infiltration, seepage: uzf-builder.
- Routing to streams or lakes: sfr-, lak-, mvr-builder. ATS details: timeseries-builder.
- 1D channels: chf-builder. It shares DFW/ZDG/CDB and the exchange code; its P1/P12 = OLF P1.
