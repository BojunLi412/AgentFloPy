A municipal well is about to start a 10-day constant-rate test in a confined sandstone aquifer and I need predicted drawdowns at our observation well to set the logger ranges. The aquifer is 25 m thick, horizontal, homogeneous and isotropic with hydraulic conductivity 60 ft/d, and the storativity from an earlier test is 3.0e-4 (dimensionless). The production well fully penetrates the aquifer and will pump 350 US gal/min continuously from t = 0. The observation well is 85 m from the production well and also fully penetrates the aquifer. The aquifer is laterally extensive: build the MODFLOW 6 model domain large enough that lateral boundaries have no influence over 10 days, and use a grid and time stepping fine enough that the drawdown at the observation well is accurate to better than 1%. Head before pumping is uniform. Report the drawdown at the observation well, in metres, at 1 day (key s_obs_1d_m) and at 10 days (key s_obs_10d_m) after pumping starts.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `s_obs_1d_m`
- `s_obs_10d_m`

Compute every value from MODFLOW 6 output written by your own model run.
