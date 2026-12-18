Simulate one year of a managed-aquifer-recharge basin whose filling is decided day by day, in MODFLOW 6 with the rule applied at run time through the MODFLOW 6 API (modflowapi or xmipy with /opt/agentflopy/envs/flopy/bin/libmf6.so). Aquifer: one unconfined layer, 50 x 50 cells of 40 m (x 0-2000 m east, y 0-2000 m north, origin south-west), top 30 m, bottom 0 m, K = 15 m/d, specific yield 0.20, specific storage 1e-5 1/m; the west edge (column 1) is held at 20.0 m, other edges are no-flow; natural recharge 100 mm/yr throughout. Start with a 1-day steady-state period (natural recharge only), then 365 daily steps (operating day d runs from t = d-1 to d on the operating clock). The basin floor covers x 800-1000 m, y 1120-1280 m (exactly 20 cells). River flow on operating day d is Qr = 6.0 + 4.0 sin(2 pi (t_mid - 60)/365) m3/s with t_mid = d - 0.5. The diversion available that day is D = min(0.15 max(Qr - 7.0, 0), 0.30) m3/s, spread uniformly over the basin floor. Mound rule: if the head in the piezometer cell beneath the basin (the cell centred at x = 900 m, y = 1180 m) was above 27.0 m at the end of the previous day, the basin receives nothing that day. Report mar_volume_m3 (total volume recharged through the basin over the 365 days, from the model budget, m3) and peak_head_P1_m (highest end-of-day head in the piezometer cell, m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `mar_volume_m3`
- `peak_head_P1_m`

Compute every value from MODFLOW 6 output written by your own model run.
