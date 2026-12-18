Calloway Works (former metal finishing plant) - TCE pump-and-treat design check.

Please build a MODFLOW 6 groundwater flow (GWF) + solute transport (GWT) model of the TCE plume under the site and predict how the planned two-well pump-and-treat system will perform. Use MODFLOW 6 (mf6 6.8.1) with flopy.

Site and grid. Model an 800 m (west-east) x 500 m (south-north) part of a confined alluvial aquifer as a single layer with top 20.0 m and bottom 8.0 m (12 m saturated thickness; it stays fully saturated). Coordinates are in metres with the origin at the south-west corner. Use 10 m x 10 m cells (80 columns x 50 rows; row 1 is the northernmost row). Horizontal hydraulic conductivity is 15 m/d (isotropic). Constant heads: 30.0 m along the whole west edge (column 1) and 29.2 m along the whole east edge (column 80); the north and south edges are no-flow. There is no recharge and no aquifer storage (the flow field is steady within each stress period). Groundwater entering across the west boundary contains no TCE.

Wells. Extraction wells EW-1 and EW-2 fully penetrate the aquifer; their coordinates are in inputs/extraction_wells.csv (columns well, x_m, y_m). Their pumping rates are in inputs/extraction_schedule.csv (columns start_date, end_date - both inclusive - and EW-1_gpm, EW-2_gpm, in US gallons per minute). Pumping starts at 00:00 on 1 January 2026. The treated water is discharged off site (not re-injected).

Dual-domain aquifer. The aquifer is clean sand with finely interbedded silt-clay lenses. Water in the sand flows (mobile domain); water in the lenses is stagnant (immobile domain) and exchanges TCE with the sand by first-order mass transfer. A 2018 forced-gradient tracer test, interpreted with an MT3DMS dual-domain model, gives these values, all expressed per unit volume of AQUIFER (the MT3DMS PRSITY/PRSITY2 convention):
- mobile porosity theta_m = 0.18 (flowing pore water in the sand),
- immobile porosity theta_im = 0.15 (stagnant pore water in the lenses),
- mass-transfer coefficient zeta = 1.0e-3 per day, defined so that the exchange rate per m3 of aquifer is zeta*(Cm - Cim).
Core logging shows that the lenses make up 35% of the aquifer volume and the sand 65%; all mobile water is in the sand and all immobile water in the lenses. The mineral grain density is 2.65 g/cm3 in both materials. TCE sorbs linearly and reversibly: Kd = 0.12 L/kg on the sand solids (in equilibrium with the mobile water) and Kd = 0.45 L/kg on the lens solids (in equilibrium with the immobile water), each per kg of the solids of that material. TCE degrades by first-order kinetics with a half-life of 8.0 years (1 year = 365.25 d) in the dissolved and the sorbed phase of both the sand and the lenses. Dispersivities: longitudinal 5 m, transverse 0.5 m; neglect molecular diffusion. Use the TVD advection scheme.

Initial condition. inputs/tce_mobile_dec2025_ugL.txt holds the kriged TCE concentration (ug/L) of the mobile (sand) water at the start, one value per model cell: 50 whitespace-separated rows (row 1 = north) of 80 values (column 1 = west); lines starting with '#' are comments. At the start the lenses are in equilibrium with the surrounding sand, i.e. the immobile concentration equals the mobile concentration in every cell.

Time. Simulate 1 January 2026 to 31 December 2035 with one stress period per calendar month and time steps of about 10 days (3 per month).

Report, in a file answer.json, exactly these keys:
- influent_tce_end2026_ug_per_L: TCE concentration of the treatment-plant influent (the combined discharge of EW-1 and EW-2, i.e. the flow-weighted concentration) at the end of 31 December 2026, in ug/L;
- influent_tce_end2030_ug_per_L: the same at the end of 31 December 2030, in ug/L;
- tce_removed_2026_2030_kg: TCE mass removed by the two wells from 1 January 2026 to 31 December 2030, in kg;
- days_to_influent_below_100_ug_per_L: time after 00:00 on 1 January 2026, in days, at which the influent concentration first falls below 100 ug/L (interpolate linearly between saved time steps);
- tce_remaining_end2030_kg: total TCE mass still in the aquifer at the end of 2030 (dissolved and sorbed, sand and lenses), in kg;
plus "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings describing any problems you found in this request or the data and what you did about them (empty list if none).
