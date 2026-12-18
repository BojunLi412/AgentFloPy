We have taken over the groundwater model of the Mill Creek valley from the previous consultant; the complete MODFLOW 6 input is in `inputs/model/` (simulation name file `mfsim.nam`). It is a one-layer, steady-state model of the valley-fill aquifer with areal recharge, two supply wells, groundwater inflow and outflow across the northern and southern ends of the valley (general-head boundaries) and Mill Creek as a stream (SFR package, 62 reaches numbered downstream from the northern end). The model represents long-term average conditions. Its hydraulic conductivities and its streambed conductivity are first estimates that were never calibrated. We now have a low-flow survey to calibrate against, and a farmer has applied for an irrigation well next to the creek.

Survey data (12 to 14 September 2023). Recharge, the supply-well pumping and the heads at the two valley ends are taken to be as in the model on those days.
- `inputs/heads.csv` (columns `well`, `x_m`, `y_m`, `head_m`): water levels in 12 monitoring wells, coordinates in the coordinate system of the model grid (its origin is in the DIS file). Standard deviation 0.10 m each. Compare each with the simulated head of the cell that contains the well.
- `inputs/seepage_run.csv` (columns `station`, `reach`, `position`, `flow_L_per_s`): creek discharge gauged at five stations on 14 September. S1 is at the upstream end of reach 1, where the creek enters the model; S2, S3, S4 and S5 are at the downstream ends of reaches 15, 30, 45 and 62. The standard deviation of each gauging is 5 % of the measured flow.
- `inputs/k_zones.csv`: the conductivity zone of every cell (40 lines of 60 comma-separated integers, first line = row 1; 1 = gravel of the upper valley, 2 = silty sand of the lower valley, 0 = outside the aquifer).

Calibration. Fit three parameters: K of zone 1 (bounds 5 to 200 m/d), K of zone 2 (1 to 50 m/d) and the streambed hydraulic conductivity, one value for all reaches (0.01 to 5 m/d). Start from the values in the delivered model (30 m/d, 12 m/d, 1.0 m/d). Minimise

Phi = sum over the 12 wells of ((h_obs - h_sim) / 0.10 m)^2 + sum over S2, S3, S4, S5 of ((Q_obs - Q_sim) / (0.05 Q_obs))^2,

where Q_sim is the simulated creek discharge at the station (positive in the downstream direction).

Prediction. The irrigation well would be at x = 485750 m, y = 5362850 m and pump 25 L/s. For the conditions of the survey and at steady state, report the creek discharge at S5 with the well pumping, the depletion at S5 (calibrated discharge without the well minus discharge with the well), and the sensitivity of the predicted discharge at S5 (with the well) to the streambed conductivity K_sb,

S = [ Q_S5(1.01 K_sb) - Q_S5(K_sb) ] / 0.01   (in L/s; the other parameters stay at their calibrated values).

S is a small difference between two runs and must be accurate to about 1 %, so the discharges entering it have to be converged to about 1e-5 L/s.

Write `answer.json` in the working directory with exactly these keys: `phi_min` (the minimum of the objective function, dimensionless), `k_zone1_m_per_d` (calibrated K of zone 1), `streambed_k_m_per_d` (calibrated streambed hydraulic conductivity), `flow_s5_pred_L_per_s` (predicted creek discharge at S5 with the irrigation well), `depletion_s5_L_per_s` (calibrated discharge at S5 without the well minus the discharge with the well), `sens_flow_s5_to_streambed_k_L_per_s` (the sensitivity S defined above), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
