We are siting a supply well for a campground on Heron Island, a roughly circular island of radius 1,200 m in a water-supply reservoir. The well taps a confined sandstone aquifer that is 18 m thick (top at 285.0 m, bottom at 267.0 m above datum) and has a horizontal hydraulic conductivity of 45 ft/d. The sandstone crops out in the reservoir bed all around the shoreline, so treat the aquifer head as fixed at the reservoir level of 312.40 m at every point 1,200 m or more from the well; the aquifer is confined everywhere and the overlying clay is impermeable, so there is no recharge. The well sits at the centre of the island, is screened across the full sandstone thickness, and has a screen radius of 5 inches. It will pump 350 US gpm continuously; we want the long-term (steady-state) condition. Please build a MODFLOW 6 model (a square grid with cells no larger than 25 m is fine; treat cells whose centres are 1,200 m or more from the well as fixed-head) and represent the pumping well with the MAW package. Report, in answer.json: well_water_level_m, the steady water level inside the pumping well (m above datum), and drawdown_obs_100m_m, the steady drawdown (m) in the aquifer at an observation well 100 m due east of the pumping well.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `well_water_level_m`
- `drawdown_obs_100m_m`

Compute every value from MODFLOW 6 output written by your own model run.
