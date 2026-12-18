A fault-bounded confined compartment supplies a mine camp. Represent it as a single MODFLOW 6 cell 2,000 m x 1,250 m, confined, 25 m thick (top 0 m, bottom -25 m), storativity 5.0e-4 (K = 5 m/d is irrelevant with one cell). Initial head 100.0 m. A constant natural inflow of 400 m3/d enters the compartment (model it as an injection well) and the camp pump draws 1,800 m3/d whenever it runs. Operating rule: at the end of each day the operator reads the head; if the pump is running and the head is below 80.0 m, the pump is off for the whole next day; if the pump is off and the head is above 85.0 m, it runs for the whole next day; otherwise its status does not change. The pump runs on day 1. Simulate 365 daily time steps and apply the rule at run time through the MODFLOW 6 API (modflowapi or xmipy with /opt/agentflopy/envs/flopy/bin/libmf6.so). Report volume_pumped_m3 (total volume pumped over the 365 days, m3) and head_day365_m (head at the end of day 365, m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `volume_pumped_m3`
- `head_day365_m`

Compute every value from MODFLOW 6 output written by your own model run.
