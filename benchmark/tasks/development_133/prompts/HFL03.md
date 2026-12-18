We need the specific yield of an unconfined sand from a short pumping test, using a numerical model because of delayed drainage and partial penetration. The aquifer is homogeneous: horizontal K = 20 m/d, vertical anisotropy Kv/Kh = 0.1, specific storage 1e-5 1/m; it rests on an impermeable base at 0 m and the static water table is flat at 30.0 m. Discretise the saturated thickness into 6 equal layers of 5 m (top of the model at 30.0 m, the static water table) and allow every layer to convert between confined and unconfined. The pumping well is screened from 15 m down to the base (0 m) and pumped 300 US gal/min for 12 hours; split the rate equally among the layers its screen spans (they have equal transmissivity). The aquifer is laterally extensive: put a fixed head of 30.0 m at least 3 km from the well, use cells of about 1 m at the well growing gradually (factor <= 1.15), and at least 30 geometrically increasing time steps. Piezometer P-1 is 40 m from the well and is screened from 29 m to 26 m elevation, just below the water table. Its drawdown after 12 hours of pumping was 0.242 m. Specific yield is known to lie between 0.02 and 0.40, and in that range the simulated P-1 drawdown decreases monotonically as specific yield increases. Find the specific yield that reproduces the observed drawdown (key Sy, dimensionless), to about 2%.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `Sy`

Compute every value from MODFLOW 6 output written by your own model run.
