Simulate a single-well thermal push-pull test with MODFLOW 6 (GWF with a multi-aquifer well, GWE with MWE).

Aquifer: confined, two layers, both fully screened by the test well: an upper sand 8 m thick (top 0 m) with K = 20 m/d and a lower gravelly sand 6 m thick with K = 60 m/d; vertical K one tenth of horizontal; specific storage 1e-5 1/m; the top and bottom of the aquifer are impermeable and thermally insulated. Initial head 10 m and native temperature 12 °C everywhere; the outer edges (300 m+ from the well) are fixed heads where any entering water is at 12 °C. Well: radius 0.15 m, at the centre of the grid; well-aquifer conductance from the Thiem equation (no skin).

Test: inject 3 L/s of 35 °C water for 5 days, shut in for 2 days, then pump 3 L/s for 7 days.

Heat: porosity 0.30, grain density 2650 kg/m³, solids specific heat 0.85 kJ/kg/K, thermal conductivity of the saturated aquifer (bulk) 2.0 W/m/K (water 0.6 W/m/K), longitudinal dispersivity 1.5 m and transverse 0.15 m. Water 1000 kg/m³, 4.184 kJ/kg/K. No conductive exchange between the well bore and the aquifer.

Numerics: 1-m cells within 25 m of the well (the well cell is a 1-m cell centred on the well), cell widths growing by a factor 1.2 beyond that out to at least 300 m; 30-minute time steps; TVD advection; metres and days.

Report (a) the temperature of the water discharged by the well at the end of the 7-day pumping phase, and (b) the heat-recovery fraction: the heat recovered during pumping divided by the heat injected, both measured relative to 12 °C, i.e. sum(Q dt (T_well - 12)) over the pumping steps / (Q x 5 d x (35 - 12)).

Write answer.json with exactly these keys: "pumped_temp_end_C", "heat_recovery_fraction", plus "verified": true|false and "issues": [...] (a list of strings; not graded).
