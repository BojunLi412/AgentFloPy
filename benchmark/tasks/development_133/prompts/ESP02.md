A town aquifer will be drawn down permanently from its present head of 40.0 m to 10.0 m and I want the eventual compaction of the clay interbeds. Use a small MODFLOW 6 test model: one confined layer (top 0 m, bottom -60 m), one row of three 100 m x 100 m cells, K = 10 m/d. The two outer cells are constant-head cells held at 40.0 m during a 1-day steady-state first stress period and at 10.0 m during a second, transient stress period of 3,650 days (120 equal time steps). The middle cell contains the interbeds: no-delay, total thickness 9.0 m, elastic skeletal specific storage 1.2e-5 1/m, inelastic skeletal specific storage 3.0e-4 1/m, porosity 0.40. Earlier pumping preconsolidated the clay to a head 12.0 m below the present (initial) head. Sand: skeletal specific storage 1.0e-6 1/m, porosity 0.30. Use the CSUB package with the head-based formulation (constant specific storages) and no specific storage in STO. Report interbed_compaction_m: the cumulative interbed compaction in the middle cell at the end of the run (m).

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `interbed_compaction_m`

Compute every value from MODFLOW 6 output written by your own model run.
