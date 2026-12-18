A drainage ditch at an industrial site carried brine for 20 days before the leak was stopped; for those 20 days the ditch water seeping into the aquifer had 800 mg/L chloride, before and after it was chloride-free (take background chloride as 0). I need the chloride peak at a well 50 m downgradient. Use MODFLOW 6 (GWF + GWT) through FloPy. Treat it as a 1-D confined strip 400 m long and 6 m thick with K = 60 m/d and porosity 0.30; the ditch is a constant-head cell centred at x = 0 (head 25.0 m), and a constant head of 24.0 m at x = 400 m sets the gradient (water entering from the ditch carries the ditch concentration). Longitudinal dispersivity 2.0 m, no diffusion, conservative. Simulate 250 days from the start of the leak. Choose cell size and time steps so that numerical dispersion is negligible against the physical dispersion: the peak concentration should be accurate to about 1 %. What are the peak chloride concentration at x = 50 m and the time of that peak (days after the leak started)? Report answer.json with keys peak_conc_mg_per_L (mg/L) and time_of_peak_d (d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `peak_conc_mg_per_L`
- `time_of_peak_d`

Compute every value from MODFLOW 6 output written by your own model run.
