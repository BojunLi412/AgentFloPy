Alder Creek basin: low flows under the planned Marrow Road wellfield.

The Alder Creek Water Authority plans a new wellfield in the sandstone and has to show the regulator what it does to the low flow of Alder Creek at the end of a severe drought, allowing for the uncertainty of the model parameters. Attached are our calibrated average-conditions model of the basin (a complete MODFLOW 6 simulation in `model/`, units metres and days) and the 30 equally likely parameter sets that came out of the calibration (`parameter_sets.csv`). Please run the drought scenario described below for every parameter set and report the statistics listed at the end.

The model. Steady state; three layers (1 alluvium and glacial drift, unconfined; 2 till; 3 sandstone); an irregular basin outline; Alder Creek and its East Fork as stream reaches (the main stem is reaches 1 to 36 from north to south, the East Fork reaches 37 to 64); the lake at the southern edge as a general-head boundary; recharge; and the seven existing wells.

Parameter sets. The columns of `parameter_sets.csv` are:
- `k_mult_layer1`, `k_mult_layer3`: multipliers for the hydraulic conductivity of layer 1 and of layer 3 of the model, horizontal and vertical alike;
- `kv_till_m_per_d`: vertical hydraulic conductivity of the till (layer 2) in m/d; its horizontal conductivity stays as in the model;
- `recharge_mult`: multiplier for the recharge;
- `streambed_k_m_per_s`: hydraulic conductivity of the streambed of all reaches, in m/s;
- `sy_layer1`: specific yield of layer 1.
Everything else stays as in the model.

Scenario, for every parameter set:
1. A steady state for average conditions with the existing wells: the model as delivered, with the parameters of the set.
2. Then a drought of 24 months, simulated as 24 stress periods of 30 days with 3 equal time steps each. During the drought the recharge is 35 % of its average value and the inflow at the head of both streams is 30 % of its average value. The lake stage and the seven existing wells stay unchanged. The new wellfield pumps from the first day of the drought: three wells in the sandstone (layer 3) at (row 21, column 26), (row 23, column 23) and (row 25, column 27), 15 L/s each, 45 L/s in total. Rows and columns are counted from 1, as in the model files.

Predictions, all at the end of the drought (last time step):
- the flow of Alder Creek at the gauge, which is at the downstream end of reach 34 (the flow that leaves reach 34), in L/s;
- the drawdown at the Hollins village well, layer 1, row 23, column 28: the head in the steady state of the same parameter set minus the head at the end of the drought;
- the groundwater outflow to the lake: the net flow through the general-head boundary, all lake cells together, in L/s.

Report over the 30 sets: the mean and the 5th percentile of the gauge flow; the probability that the gauge flow is below the licence limit of 108 L/s; the 95th percentile of the drawdown at Hollins; the mean outflow to the lake. Percentiles are by linear interpolation between order statistics (the default of numpy.percentile); a probability is the number of sets in which the condition holds divided by 30.

The Authority would also like to know how much it could pump: give the largest total wellfield rate (the same three wells with equal shares, in steps of 5 L/s from 0 to 45 L/s) for which the probability of a gauge flow below 108 L/s at the end of the drought is no more than 5 %.

Write `answer.json` in the working directory with exactly these keys: `gauge_mean_Ls` (mean gauge flow at the end of the drought with the 45 L/s wellfield), `gauge_p5_Ls` (5th percentile of that gauge flow), `prob_below_min` (probability, between 0 and 1, that that gauge flow is below 108 L/s), `drawdown_hollins_p95_m` (95th percentile of the drawdown at Hollins with the 45 L/s wellfield), `lake_outflow_mean_Ls` (mean groundwater outflow to the lake at the end of the drought with the 45 L/s wellfield), `max_wellfield_rate_Ls` (largest wellfield rate that keeps the probability of a gauge flow below 108 L/s at or under 5 %), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
