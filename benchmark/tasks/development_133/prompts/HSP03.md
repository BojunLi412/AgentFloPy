A three-well field next to a stream is run by a priority rule driven by a monitoring well, and I need a year of operation simulated in MODFLOW 6 with the rule applied at run time through the MODFLOW 6 API (modflowapi or xmipy with /opt/agentflopy/envs/flopy/bin/libmf6.so). Aquifer: one unconfined layer, 40 rows x 60 columns of 50 m (x 0-3000 m east, y 0-2000 m north, origin at the south-west corner), top 40 m, bottom 0 m, K = 25 m/d, specific yield 0.15, specific storage 1e-5 1/m; no-flow except the stream. The stream runs along the northern row of cells (one 50 m reach per cell): stage 35.0 m, streambed bottom 33.0 m, streambed 12 m wide and 1.5 m thick with vertical K 0.3 m/d. Initial condition: a 1-day steady-state period with 150 mm/yr recharge and no pumping; then 365 daily time steps without recharge. Wells (priority order) W1 at (1025, 1375), W2 at (1525, 1375) and W3 at (2025, 1375), each 400 US gpm when running; all three run on day 1. Monitoring well MW at (1925, 1375) (use its cell head). Rule, applied once per day: at the end of each day read the MW head h; if h < 34.20 m, shut down the lowest-priority running well for the next day; if h > 34.32 m, restart the highest-priority stopped well for the next day; otherwise change nothing (at most one change per day). Report volume_pumped_m3 (total volume pumped by the field over the 365 days, m3) and n_shutdowns (number of shut-down actions during the year).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `volume_pumped_m3`
- `n_shutdowns`

Compute every value from MODFLOW 6 output written by your own model run.
