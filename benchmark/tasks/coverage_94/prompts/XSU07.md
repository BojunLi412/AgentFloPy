Wexcombe: which measurement is worth making before we size the treatment plant?

Supply well PW-2 at Wexcombe pumps TCE that leaked from a degreasing sump between 1996 and 2015. The utility has to size a treatment plant for the highest TCE concentration PW-2 will ever deliver, and that prediction is uncertain. There is money for one more measurement, to be taken at the end of 2026, and there are three candidates. Please quantify, with a first-order (linear) uncertainty analysis on our transport model, how much each candidate would reduce the uncertainty of the predicted peak.

Files:
- `model/`: our calibrated MODFLOW 6 flow and transport model, a complete simulation that runs as delivered. Units are metres and days; concentrations are in mg/L. The simulation starts on 1 January 1996 and ends on 31 December 2040 (a year is 365.25 days): stress period 1 covers 1996 to 2015 with the leak active, stress period 2 covers 2016 to 2040, after the sump was removed. There are two layers; in layer 2 a palaeochannel of high conductivity (zone 2) cuts through the sand (zone 1). PW-2 is screened in both layers.
- `zones_layer2.txt`: the zone number of every cell of layer 2 (30 rows of 60 values, row 1 first).
- `parameters.csv`: the six uncertain parameters with the columns `parameter`, `model_input` (what the parameter stands for in the model) and `sd_log10`, the prior standard deviation of log10 of the parameter. The parameters are independent a priori and their base values are the values in the model.
- `candidate_measurements.csv`: the three candidates with the columns `id`, `measurement`, `quantity` (head or concentration), `layer`, `row`, `column` (counted from 1, as in the model files), `date`, and the measurement error `error_sd` with its `unit`. For TCE samples from monitoring wells we use a total error (sampling, laboratory and how well one model cell represents a well) of 40 ug/L, one standard deviation; a head in a surveyed piezometer is good to 0.03 m. The sampling date, the end of 2026, is the end of a time step of the model.

Prediction. y is the highest TCE concentration of the water pumped by PW-2 at the end of any time step of the simulation, in ug/L.

Sensitivities. Multiply one parameter at a time by 1.02, with the others at their base values, rerun the model and compute for the prediction y and for the simulated value of each candidate measurement (at its cell and date) the sensitivity per log10 cycle of the parameter,

s = [ f(1.02 p) - f(p) ] / log10(1.02).

Uncertainty. Let C be the diagonal prior covariance matrix of the six log10 parameters, s_y the vector of the six sensitivities of the prediction, and s_o the vector of sensitivities of a candidate measurement o whose error variance is r (the square of its error standard deviation, in the unit of o). Then
- the prior variance of the prediction is var = s_y' C s_y;
- the variance of the prediction after measurement o has been made is var_post = var - (s_y' C s_o)^2 / (s_o' C s_o + r).
Report standard deviations (square roots of these variances) in ug/L, each candidate on its own.

Write `answer.json` in the working directory with exactly these keys: `peak_pw2_ugL` (the prediction y for the base parameters), `sd_prior_ugL` (prior standard deviation of y), `s_peak_porosity_ugL` (sensitivity of y per log10 cycle of the porosity), `s_peak_halflife_ugL` (sensitivity of y per log10 cycle of the half-life), `sd_post_A_ugL` (standard deviation of y after measurement A), `sd_post_B_ugL` (standard deviation of y after measurement B), `sd_post_C_ugL` (standard deviation of y after measurement C), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
