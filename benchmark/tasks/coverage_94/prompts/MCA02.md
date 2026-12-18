We ran a bromide tracer test in the shallow sand aquifer of the Rhoenfeld research site to obtain transport parameters. Please interpret the test with a MODFLOW 6 flow and transport model set up exactly as follows, and predict what arrives at the site boundary.

Flow model. One confined layer of 40 rows by 120 columns of 1 m by 1 m cells; the west edge of the grid is x = 0 and the south edge is y = 0 (row 1 is the northern row, column 1 the western column). The aquifer lies between 14 m and 20 m elevation (6 m thick). Hydraulic conductivity, isotropic, is given cell by cell in `inputs/k_field.csv`: 40 lines of 120 comma-separated values in m/d, the first line is row 1 (north). Flow is steady, from a constant head of 25.60 m in all cells of column 1 to a constant head of 25.00 m in all cells of column 120; the northern and southern edges are no-flow boundaries.

Transport model. Advection with the TVD scheme; dispersion in the default formulation of MODFLOW 6 (XT3D), with a transverse horizontal dispersivity of one fifth of the longitudinal dispersivity; no molecular diffusion, no sorption, no decay. The initial bromide concentration is zero and the water entering across the western boundary carries no bromide.

Tracer release. 5 kg of bromide was released in the injection well INJ (x = 20.5 m, y = 19.5 m) at a constant rate over the first 2 days. The injected water volume was negligible: represent the release as a mass source in the cell that contains INJ, without adding water.

Time stepping. The 2 days of the release in 4 time steps of 0.5 day, after that time steps of 1 day.

Data. `inputs/bromide.csv` (columns `well`, `day`, `conc_mg_L`, `nd`, `sd_mg_L`) holds the samples from the monitoring wells MW-1 (x = 35.5 m, y = 19.5 m) and MW-2 (x = 50.5 m, y = 19.5 m), taken every 5 days from day 10 to day 150 after the start of the release, with the standard deviation of each analysis. Samples below the reporting limit of 0.5 mg/L are flagged `nd` = 1 (their concentration field holds the reporting limit) and are not to be used. Compare each remaining sample with the simulated concentration of the cell that contains the well at the end of that day.

Calibration. Fit the longitudinal dispersivity (bounds 0.3 to 8 m, start 1.0 m) and the porosity (bounds 0.15 to 0.45, start 0.25). Minimise

Phi = sum over the samples above the reporting limit of ((c_obs - c_sim) / sd)^2.

Prediction. PB-1 is a well on the site boundary at x = 75.5 m, y = 19.5 m. Continue the simulation with the calibrated parameters to day 300 and report the bromide concentration in the cell of PB-1 at the end of day 200, and the highest concentration reached there at any time-step end up to day 300.

Write `answer.json` in the working directory with exactly these keys: `phi_min` (the minimum of the objective function, dimensionless), `alpha_l_m` (calibrated longitudinal dispersivity), `porosity` (calibrated porosity, dimensionless), `conc_pb1_day200_mg_per_L` (predicted bromide concentration at PB-1 at the end of day 200), `peak_conc_pb1_mg_per_L` (highest predicted bromide concentration at PB-1 up to day 300), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
