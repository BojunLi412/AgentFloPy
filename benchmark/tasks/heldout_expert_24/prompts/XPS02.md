Seawater-intrusion forecast for the Pelican Bay coastal wellfield with MODFLOW 6 variable-density flow and transport (GWF + GWT + BUY).

Model a two-dimensional vertical cross-section perpendicular to the coast, 1 m wide (all flows per metre of coastline). x is the horizontal distance from the coastline (positive inland, negative offshore); elevations are metres relative to mean sea level; the sea surface is at 0 m.
Aquifer: confined sand from -20 m to -70 m, extending from x = -800 m (where it is cut by the sea) to x = +3,200 m (inland model boundary); Kh 25 m/d, Kv 2.5 m/d, specific storage 1e-5 1/m, porosity 0.30. Grid: 160 columns of 25 m and 20 layers of 2.5 m. The aquifer base is impermeable; onshore (x > 0) the top is sealed by thick clay.
Sea boundaries. (1) Offshore (x < 0) the aquifer is overlain by 8 m of clay (vertical hydraulic conductivity 0.005 m/d) between the sea floor at -12 m and the aquifer top at -20 m. Represent the exchange with the sea through this clay as a head-dependent boundary on the top-layer cells offshore of the coastline (excluding the first column), conductance = clay Kv x cell plan area / 8 m; the boundary fluid is the sea (seawater at mean sea level), referenced at the sea floor (-12 m). (2) The aquifer face at x = -800 m is in direct contact with the sea: the cells of the first model column are held at sea level and at seawater concentration at all times.
Inland boundary: regional freshwater inflow of 1.05 m3/d per metre of coastline (chloride 0 mg/L) entering uniformly over the 20 layers of the last column.
Fluid: chloride is the transported species (mg/L). Fresh water: 0 mg/L, 1,000 kg/m3; seawater: 19,000 mg/L, 1,025 kg/m3; density varies linearly with chloride; ignore viscosity changes.
Transport: porosity 0.30; longitudinal dispersivity 20 m; transverse dispersivity 2.0 m in the horizontal plane and 0.4 m in the vertical direction; effective molecular diffusion coefficient 8.64e-5 m2/d; TVD advection.
Initial condition (1990-01-01, pre-development): inputs/chloride_1990.txt holds the chloride field (mg/L) on the model grid: 20 rows = layers from top to bottom, 160 columns from x = -800 m to +3,200 m. Initial heads 0.5 m.
Wellfield: a 3,000-m long line of production wells parallel to the coast in the column centred at x = +312.5 m, screened from -45 m to -65 m; represent it as an extraction per metre of coastline equal to the wellfield production divided by 3,000 m, split equally over the screened cells. inputs/wellfield_production.csv (year, production_ML_per_yr) gives the annual production in megalitres per year for 1990-2024; from 2025 to 2039 the 2024 production continues.
Time: 1990-01-01 to 2040-01-01, one stress period per calendar year (365.25 d) with time steps of one month (12 per year) or shorter.

Report in answer.json:
- toe_2024_m: x (m) where the 9,500 mg/L isochlor (50 % seawater) meets the aquifer base on 2025-01-01 (interpolate linearly between the cell centres of the bottom layer);
- year_pumped_exceeds_250: date (decimal year, e.g. 2031.25) when the flow-weighted chloride of the pumped water first reaches 250 mg/L (interpolate linearly between time steps);
- chloride_pumped_2039_mgL: flow-weighted chloride of the pumped water on 2040-01-01;
- toe_2039_m: x (m) of the 9,500 mg/L toe on 2040-01-01.
Write answer.json with exactly these keys (numbers in the units named by the key) plus "verified": true|false (did you verify your model and answer) and "issues": [short strings: problems found in the request or data and what you did about them].
