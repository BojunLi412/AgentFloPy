An irrigation well pumps a confined gravel aquifer under a leaky clay and a water-table sand. Please model one season in MODFLOW 6. Grid: 101 x 101 cells of 100 m, three layers: layer 1 water-table sand (top 40 m, bottom 22 m; Kh 15, Kv 3 m/d; specific yield 0.18; specific storage 1e-5 1/m), layer 2 clay (22 to 16 m; Kh 0.01, Kv 0.0005 m/d; specific storage 2e-4 1/m), layer 3 gravel (16 to -14 m; Kh 12, Kv 2.4 m/d; storativity 3.0e-4). Initial heads are 35.0 m everywhere. The perimeter cells of layer 1 are held at 35.0 m; layers 2 and 3 have no-flow outer boundaries. The well is in layer 3 in the centre cell (row 51, column 51, 1-based). The season starts on 1 April (t = 0). Metered monthly average rates (US gpm): April 250, May 600, June 900, July 1100, August 800, September 300, then off from 1 October to 31 December (92 days); each rate applies uniformly through its month (30, 31, 30, 31, 31, 30 days). Supply the schedule as a MODFLOW 6 time series and record the observation wells with the OBS utility: OW-1 in layer 3 and OW-2 in layer 1, both in row 51, column 55 (400 m east). Report time_ow1_drawdown_4p5m_d: days after 1 April when the OW-1 drawdown first reaches 4.5 m (to within a day); and ow2_drawdown_end_sep_m: OW-2 drawdown at the end of 30 September (t = 183 d), in m.

---
When you are done, write `answer.json` in your working directory with exactly these keys
(numbers in the units the key names state; JSON numbers, not strings):

- `time_ow1_drawdown_4p5m_d`
- `ow2_drawdown_end_sep_m`

Compute every value from MODFLOW 6 output written by your own model run.
