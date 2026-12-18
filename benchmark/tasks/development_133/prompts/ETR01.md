We are running a bromide tracer test in a laboratory sand column and I want a MODFLOW 6 model to compare with the sampling-port data. Use MODFLOW 6 (GWF + GWT) through FloPy. The column is 30 cm long with a 5.0 cm inner diameter, packed uniformly with sand of porosity 0.38. A peristaltic pump delivers solution into the inlet end at a constant 2.0 mL/min; the outlet end discharges to a constant-level overflow. The column was flushed with bromide-free water beforehand. At t = 0 the pump feed is switched from bromide-free water to a 100 mg/L bromide solution (same pumping rate). Longitudinal dispersivity is 1.0 cm; neglect molecular diffusion; bromide is conservative. Treat the column as one-dimensional, use cells of 1 mm along the column (300 cells), a time step of 0.05 min and the TVD advection scheme. What is the bromide concentration in the pore water at the sampling port 4.0 cm from the inlet face, 15 minutes after the switch? Interpolate linearly between cell centres. Report answer.json with key conc_port_15min_mg_per_L (mg/L).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `conc_port_15min_mg_per_L`

Compute every value from MODFLOW 6 output written by your own model run.
