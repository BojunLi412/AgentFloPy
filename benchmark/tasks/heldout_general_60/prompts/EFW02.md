A pumping test is planned in a confined sandstone aquifer and I want to predict the drawdown at the observation well. The aquifer is 18 m thick (top at 30 m, bottom at 12 m elevation), homogeneous and isotropic, with hydraulic conductivity 1.2e-4 m/s and storativity 3.0e-4. It is confined above and below by impermeable strata and is laterally extensive: treat it as infinite, so make the model large enough that its edges do not affect the result. The static head is 50.0 m everywhere. The fully penetrating pumping well will discharge a constant 15 L/s starting at t = 0. The observation well is 120 m from the pumping well and is also fully penetrating.

Use a transient MODFLOW 6 model, and choose the grid and time stepping so that the reported drawdowns are converged to within 1 %.

Report the drawdown at the observation well 6 hours and 36 hours after pumping starts (m).

Write answer.json with exactly these keys: "drawdown_obs_6h_m", "drawdown_obs_36h_m", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.
