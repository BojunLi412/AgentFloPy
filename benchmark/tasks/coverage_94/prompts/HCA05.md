The Kessel plain water board wants its groundwater model turned into a transient tool for drought planning. The existing steady-state MODFLOW 6 model is in `inputs/model/` (simulation name file `mfsim.nam`): one layer of 24 rows by 32 columns of 250 m cells, a calibrated hydraulic-conductivity field, the river along the western edge, uniform recharge of 150 mm/yr and the three wells W1, W2 and W3 of the Kessel wellfield at their long-term average rates. It represents average conditions of 2009 to 2018, and its transmissivity (fixed saturated thickness) is to be kept as it is. The aquifer is a water-table aquifer: water is released from storage by drainage at the water table (specific yield, to be fitted; specific storage 1e-6 per m).

Data for 2019 to 2021:
- `inputs/precipitation.csv` (columns `month`, `precip_mm`): monthly precipitation totals. Recharge in a month is a fixed fraction of that month's precipitation, uniform over the model.
- `inputs/pumping.csv` (columns `month`, `W1_m3_per_d`, `W2_m3_per_d`, `W3_m3_per_d`): monthly mean pumping rate of each well, from the utility's telemetry. For orientation, the wellfield's metered abstraction was 1.141 million m3 in 2019, 1.310 million m3 in 2020 and 1.378 million m3 in 2021.
- `inputs/heads_2019_2021.csv` (columns `date`, `OW-1_head_m`, `OW-2_head_m`, `OW-3_head_m`, `OW-4_head_m`): heads measured on the last day of every month in four observation wells. Their cells are OW-1 row 8, column 14; OW-2 row 13, column 20; OW-3 row 18, column 25; OW-4 row 12, column 28 (rows counted from the north, columns from the west, starting at 1).

Transient model. Simulate 1 January 2019 to 31 December 2021 with one stress period per calendar month (its true number of days) and 3 equal time steps per month. The state on 1 January 2019 is the steady state of the delivered model with its average recharge and pumping. In each month apply that month's recharge and pumping rates.

Calibration. Fit the specific yield (bounds 0.02 to 0.35, start 0.20) and the recharge fraction (bounds 0.05 to 0.50, start 0.30). Minimise

Phi = sum over the four wells and the 36 month ends of (h_obs - h_sim)^2   (in m^2),

where h_sim is the head of the well's cell at the end of the month.

Forecast. With the calibrated parameters continue the run through 2022 (12 more monthly stress periods, same time stepping) for a dry year: every month of 2022 has 60 % of the precipitation of the same month of 2021, and every well pumps 15 % more than in the same month of 2021. Report the head at OW-2 on 31 December 2022.

Write `answer.json` in the working directory with exactly these keys: `phi_min_m2` (the minimum of the objective function), `specific_yield` (calibrated specific yield, dimensionless), `recharge_fraction` (calibrated fraction of precipitation that becomes recharge, dimensionless), `head_ow2_end_2022_m` (simulated head at OW-2 on 31 December 2022 in the dry-year scenario), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
