An old artesian well on a farm in the Dakota sandstone has been capped for years and the owner wants to open it to fill a stock pond. The confined sandstone is 15 m thick (top 110.0 m, bottom 95.0 m above sea level) with a horizontal hydraulic conductivity of 30 ft/d, and is overlain by tight shale. Its recharge outcrop is a long, straight line 600 m due west of the well, where the aquifer head is 152.0 m; the aquifer extends for many kilometres to the north, south and east with no other inflows or outflows (treat it as a half-plane bounded only by the outcrop line; a model domain extending at least 5 km from the well to the north, south and east is adequate). With the well capped, the head is 152.0 m everywhere. The well is screened over the full sandstone thickness and has a screen radius of 4 inches. Its discharge pipe outlet is at 128.6 m. A pump test on the outlet showed that free-flow discharge is proportional to the water level in the well above the outlet, at 25 US gallons per minute per foot of water level above the outlet; use a flow-reduction length of 0.5 m. Build a steady-state MODFLOW 6 model in metres and days with the well as a MAW flowing well (no pumping) and report in answer.json: flow_rate_L_per_s, the steady free-flowing discharge (L/s), and well_water_level_m, the steady water level (head) in the well while it flows (m above sea level).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `flow_rate_L_per_s`
- `well_water_level_m`

Compute every value from MODFLOW 6 output written by your own model run.
