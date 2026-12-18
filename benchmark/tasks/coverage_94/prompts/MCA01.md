We are completing the groundwater study for the Selby valley water co-operative. Before we assess a second supply well we need the steady-state model calibrated to the spring survey. Please build the model exactly as described below, so that your numbers can be compared with ours.

Model. One unconfined layer of 30 rows by 50 columns of 100 m square cells, steady state. The west edge of the grid is x = 0 and the south edge is y = 0; row 1 is the northern row and column 1 the western column. The aquifer base is at elevation 0 m everywhere and the land surface at 50 m (the water table stays far below it). Transmissivity is K times the saturated thickness (head minus base); use the standard MODFLOW 6 formulation (no Newton-Raphson option).

Hydraulic conductivity is isotropic and uniform within each of two zones. The zone map is `inputs/zones.csv`: 30 lines of 50 comma-separated integers, the first line is row 1 (north), 1 = sand, 2 = gravel of an old river channel.

Boundaries.
- The river occupies the whole southern row (row 30, columns 1 to 50) as a head-dependent river boundary. Its stage falls linearly from 26.0 m at the centre of column 1 to 22.0 m at the centre of column 50. The river is 20 m wide, the bed is 1 m thick with a vertical K of 0.25 m/d (conductance of a cell = bed K x width x 100 m reach length / bed thickness), and the river bottom lies 2 m below the stage.
- A canal held at 21.0 m runs along the eastern column (column 50, rows 1 to 29): constant head.
- The northern and western edges are no-flow boundaries.
- Recharge is uniform over all cells (it is a calibration parameter).
- Supply well PW-1, in the cell at row 12, column 20, pumped 12 L/s during the survey.

Observations. `inputs/heads.csv` (columns `well`, `x_m`, `y_m`, `head_m`, `sd_m`) holds the water levels of 14 wells with the standard deviation of each measurement (0.05 m for surveyed well heads, 0.40 m where the reference elevation was taken from the terrain model). Compare each with the simulated head of the cell that contains the well. `inputs/river_gain.csv` (columns `gain_L_per_s`, `sd_L_per_s`) gives the net gain of the river from groundwater over the whole modelled reach, from differential gauging on the survey day, and its standard deviation.

Calibration. Fit three parameters: K of the sand (bounds 1 to 50 m/d, start 5 m/d), K of the gravel (5 to 200 m/d, start 20 m/d) and recharge (50 to 500 mm/yr, start 150 mm/yr; one year is 365.25 days). Minimise

Phi = sum over the 14 wells of ((h_obs - h_sim) / sd)^2 + ((G_obs - G_sim) / sd_G)^2,

where G_sim is the simulated net flow from the aquifer to the river, summed over all river cells and expressed in L/s (positive when the river gains).

Prediction. With the calibrated parameters, add the planned well PW-2 at x = 3250 m, y = 1850 m pumping 20 L/s, with PW-1 still pumping 12 L/s, and report the steady head at monitoring well B-08 (simulated head of its cell) and the net river gain.

Write `answer.json` in the working directory with exactly these keys: `phi_min` (the minimum of the objective function, dimensionless), `k_sand_m_per_d` (calibrated K of the sand), `k_gravel_m_per_d` (calibrated K of the gravel), `recharge_mm_per_yr` (calibrated recharge), `head_b08_pred_m` (predicted head at B-08 with PW-2 pumping), `river_gain_pred_L_per_s` (predicted net river gain with PW-2 pumping), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
