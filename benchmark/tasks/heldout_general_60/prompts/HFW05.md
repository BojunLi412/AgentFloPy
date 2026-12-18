Please interpret a constant-rate pumping test with a MODFLOW 6 model.

Aquifer: confined sand with its top at 0 m and bottom at -30 m (b = 30 m), bounded above and below by impermeable clay, homogeneous, with vertical hydraulic conductivity equal to one tenth of the horizontal conductivity. The static head is 10.0 m everywhere. The test well (radius 0.10 m, no skin) is screened from -2 m to -10 m only and was pumped at 10 L/s for 1 day.

Observed drawdowns (m) at t = 0.02, 0.1, 0.3 and 1.0 days after pumping started:
- P1, 15 m from the well, screened -4 to -5 m: 1.795 | 2.106 | 2.316 | 2.547
- P2, 15 m from the well, screened -27 to -28 m: 0.771 | 1.082 | 1.292 | 1.523
- P3, 60 m from the well, screened -14 to -15 m: 0.690 | 0.998 | 1.208 | 1.438

Model set-up: 15 layers of 2 m; a radial-type grid (for example concentric rings) or any grid that is fine around the well, extending at least 8 km from the well with a no-flow outer boundary; the pumping well as a multi-aquifer well (MAW); time steps fine enough that the simulated drawdowns are accurate to about 1 mm. Fit the horizontal hydraulic conductivity and the specific storage to the 12 drawdowns.

Report the aquifer transmissivity T = Kh * b (m2/d) and the storativity S = Ss * b (dimensionless).

Write answer.json with exactly these keys: "transmissivity_m2_per_d", "storativity", plus "verified": true|false and "issues": [...] (a list of strings). Use the units given in the key names.
