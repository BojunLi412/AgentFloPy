A spring-fed seep supports a protected habitat, and a well field is planned in the gravel beneath it. We need to know how quickly the spring flow will decline. Use this grid: 25 m x 25 m cells over 0 <= x <= 3000 m (east), 0 <= y <= 2000 m (north), two layers. Layer 1: unconfined sand, top 45 m, bottom 15 m, Kh = 6 m/d, Kv = 0.06 m/d, specific yield 0.12, Ss = 5e-5 1/m. Layer 2: confined gravel, 15 m to -5 m, Kh = 35 m/d, Kv = 3.5 m/d, Ss = 2e-6 1/m. Boundaries: fixed head 34.0 m in both layers along the westernmost column; other edges no-flow. Recharge 250 mm/yr (365 d/yr). The seep zone is the rectangle 1800 <= x <= 2100 m, 950 <= y <= 1050 m (all layer-1 cells whose centres fall inside it); groundwater discharges there whenever the water table is above the seep outlet elevation of 32.0 m, with a seepage-face leakance of 0.5 per day (discharge per unit plan area = 0.5 1/d x (head - 32.0 m)). Before pumping the system is in equilibrium with the recharge and boundaries. At t = 0 a well in the gravel, in the cell centred at (2212.5, 512.5) m, starts pumping 40 L/s continuously. Simulate 2 years with time steps of 5 days or less. Report: the time after pumping starts at which the total seep discharge first falls to 50% of its pre-pumping value, in days, linearly interpolated between time steps (key t50_days); and the total seep discharge one year after pumping starts, in m^3/d (key q_spring_365d_m3_per_d).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `t50_days`
- `q_spring_365d_m3_per_d`

Compute every value from MODFLOW 6 output written by your own model run.
