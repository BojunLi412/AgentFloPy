Use the MODFLOW 6 channel-flow (CHF) model to compute the steady water depth in a concrete flood channel. The MODFLOW 6.8.1 release refuses CHF models ("still under development"), so run the nightly development build /opt/agentflopy/envs/mf6-develop/mf6 (6.9.0.dev0); flopy 3.11 has no CHF classes, so write those input files yourself.

Channel: straight, 3000 m long, rectangular section 4.0 m wide with vertical concrete walls 3.0 m high, Manning n = 0.016 s m^-1/3, bed slope 0.0009, invert elevation 120.0 m at the upstream end (x = 0). Discretise it into 30 reaches of 100 m (DISV1D); each reach bottom is the invert at the reach midpoint.
Flow: a steady inflow of 6.5 m3/s enters the upstream reach. Downstream of the last reach the channel continues with the same section and slope (zero-depth-gradient outlet on the last reach).

Report the steady water depth (m) in reach 15 (x = 1400-1500 m).

Write answer.json in the working directory with exactly these keys: {"depth_reach15_m": <number>, "verified": true|false, "issues": [<strings>]}. Numbers must come from your MODFLOW 6 run.
