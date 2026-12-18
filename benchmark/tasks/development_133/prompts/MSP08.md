A municipal well is throttled to protect a wetland, and I want the dry-season outcome simulated in MODFLOW 6 with the rule applied at run time through the MODFLOW 6 API (modflowapi or xmipy with /opt/agentflopy/envs/flopy/bin/libmf6.so). Aquifer: one unconfined layer, 41 x 41 cells of 50 m, top 30 m, bottom 0 m, K = 12 m/d, specific yield 12 %, specific storage 1e-5 1/m; solve it with MODFLOW 6's standard formulation (do not use the NEWTON option). A river runs along the westernmost column: stage 26.0 m, bed bottom 24.0 m, conductance 400 m2/d per cell. Initial condition: a 1-day steady-state period with 250 mm/yr recharge (365.25 days per year) and no pumping. Then 180 daily time steps with no recharge. The well is at row 21, column 21 (1-based), nominal rate 46.3 L/s; the wetland sentinel is the cell at row 21, column 27. Rule: on day 1 the well pumps the nominal rate; at the end of every day read the sentinel head h; for the next day multiply the current rate by 0.8 if h < 27.0 m, multiply it by 1.1 (but not above the nominal rate) if h > 27.3 m, otherwise keep it. Report volume_pumped_180d_m3 (total volume pumped over the 180 days, m3) and sentinel_head_day180_m (sentinel head at the end of day 180, m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `volume_pumped_180d_m3`
- `sentinel_head_day180_m`

Compute every value from MODFLOW 6 output written by your own model run.
