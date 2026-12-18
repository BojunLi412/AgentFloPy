Seepage under a small dam abutment, as 1-D confined flow per metre of width in MODFLOW 6. The aquifer is 35 m thick (top 45 m, bottom 10 m), K = 8 m/d, specific storage 1e-5 1/m. The reservoir side is held at 62.0 m and the downstream side at 40.0 m, at cell centres 900 m apart; use 10 m cells (91 columns with centres at x = 0, 10, ..., 900 m). Stress periods: 1 day steady state; then transient to day 100 (20 steps); then transient from day 100 to day 365 (53 steps). A grout curtain occupying x = 395-425 m (the three cells centred at 400, 410 and 420 m) is completed at day 100: from then on those cells have K = 2.0e-5 cm/s. Change the conductivity during the run with the TVK package. Report seepage_before_m3_per_d_per_m (seepage at day 100, the end of the second period, before the curtain acts), seepage_day365_m3_per_d_per_m (seepage at day 365) and head_x300_day365_m (head at x = 300 m at day 365), seepage in m3/day per metre width.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `seepage_before_m3_per_d_per_m`
- `seepage_day365_m3_per_d_per_m`
- `head_x300_day365_m`

Compute every value from MODFLOW 6 output written by your own model run.
