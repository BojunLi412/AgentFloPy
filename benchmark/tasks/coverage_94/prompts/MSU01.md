The town of Harlow is about to commission production well PW-3 in the buried-valley gravel beneath Kettle Creek. Before the licence hearing the water board wants to know which aquifer properties control the impact of the well, so that it can decide what is worth measuring. Please build a MODFLOW 6 model and give me the predicted impact after the first pumping season together with its sensitivity to the main parameters.

Site and model. The model area is a rectangle 6,000 m east-west by 4,000 m north-south (x from 0 at the west edge, y from 0 at the south edge), closed on all four sides (valley walls and groundwater divides). Use 50 m square cells (80 rows, 120 columns; rows are numbered from the north) and three layers:
- Layer 1, upper sand, from the land surface at 70 m down to 40 m elevation, unconfined: horizontal K 25 m/d, vertical K 2.5 m/d, specific yield 0.18, specific storage 1e-5 1/m.
- Layer 2, silty clay aquitard, 40 m to 34 m: isotropic, K = 2e-8 m/s, specific storage 1e-5 1/m.
- Layer 3, lower gravel, 34 m to 14 m, confined, isotropic. Inside the buried channel, which is the band 1,400 m <= y <= 2,600 m across the whole width of the model, K = 6e-4 m/s; outside the band K = 6e-5 m/s. Specific storage 5e-6 1/m.

Recharge is 220 mm/yr everywhere (365-day year). Kettle Creek runs from west to east over the full length of the model along the row of cells centred on y = 2,025 m, in layer 1: stage 55.0 m, bed bottom 53.0 m. The bed is 12 m wide and 0.5 m thick with a vertical K of 0.05 m/d, so the river conductance is 60 m2/d for each 50 m cell.

PW-3 is screened in layer 3 at x = 2,975 m, y = 2,825 m and will pump 35 L/s. Observation well OW-7 is screened in layer 3 at x = 3,475 m, y = 2,225 m.

Simulation. First a steady state without pumping, then 180 days of pumping at the constant rate, in 30 time steps that grow by a factor of 1.15.

Predictions, both at the end of day 180:
- the drawdown at OW-7: the head in the OW-7 cell in the steady state before pumping minus the head after 180 days of pumping;
- the depletion of Kettle Creek: the net groundwater discharge to the river before pumping minus the net discharge after 180 days of pumping, in L/s.

Sensitivities. The parameters are (1) the K of the buried-channel gravel in layer 3, (2) the K of the aquitard, (3) the specific yield of the upper sand and (4) the river conductance (all river cells together). Increase one parameter at a time by 1 %, with all others at their base values, rerun the steady state and the pumping period, and report the scaled sensitivity

css = [ y(1.01 p) - y(p) ] / 0.01

where y is the prediction of the perturbed run or of the base run, each measured against that run's own steady state before pumping. The css has the unit of the prediction: it is the change of the prediction per 100 % change of the parameter, by forward difference. Solve the flow equation tightly enough that the sensitivities are good to three significant figures.

Write `answer.json` in the working directory with exactly these keys: `drawdown_ow7_m` (drawdown at OW-7 after 180 days, base case), `depletion_Ls` (depletion of Kettle Creek after 180 days, base case, in L/s), `css_drawdown_kchannel_m` (scaled sensitivity of the drawdown to the K of the buried-channel gravel), `css_drawdown_kvaquitard_m` (scaled sensitivity of the drawdown to the K of the aquitard), `css_depletion_sy_Ls` (scaled sensitivity of the depletion to the specific yield of the upper sand), `css_depletion_criv_Ls` (scaled sensitivity of the depletion to the river conductance), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
