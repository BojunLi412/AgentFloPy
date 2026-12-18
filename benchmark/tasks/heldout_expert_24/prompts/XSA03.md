Spring-flow protection plan for the Mill Springs well field (MODFLOW 6 API).

Under a habitat conservation plan a utility must curtail its three production wells whenever the discharge of Mill Springs drops. Simulate calendar year 2025 with MODFLOW 6 and apply the weekly curtailment rule at run time through the MODFLOW 6 API (modflowapi or xmipy) with the shared library /opt/agentflopy/envs/flopy/bin/libmf6.so (MODFLOW 6.8.1).

Data. inputs/planned_monthly_2025.csv lists the planned (uncurtailed) production of each well per month (columns month YYYY-MM, well_id, planned_acft in acre-ft). The utility's 2025 water-supply plan totals 2,835.1 acre-ft. Each well's planned rate is constant within a month (monthly volume / number of days in that month). Check the data; if anything is inconsistent, correct it, use the corrected value and list what you changed in answer.json under "issues".

Model (feet, days). DIS grid with 2 layers and 32 rows x 42 columns of 500 ft cells; x runs 0-21,000 ft east, y 0-16,000 ft north, row 1 is the northernmost row. Top 900 ft; layer bottoms 820 and 600 ft.
- Layer 1 (residuum): Kh 20 ft/d, Kv 2 ft/d, convertible (unconfined), Sy 0.06, Ss 1e-5 1/ft.
- Layer 2 (limestone): Kh 120 ft/d, Kv 12 ft/d, confined, Ss 2e-6 1/ft.
- Recharge to layer 1, uniform in space, monthly totals in inches spread evenly over the days of the month: Jan 1.0, Feb 1.1, Mar 1.2, Apr 0.9, May 0.5, Jun 0.2, Jul 0.05, Aug 0.05, Sep 0.1, Oct 0.3, Nov 0.7, Dec 0.9.
- General-head boundaries (per cell): column 1 layer 1 at 880 ft, 500 ft2/d; column 1 layer 2 at 869 ft, 4,000 ft2/d; column 42 layer 2 at 835 ft, 1,000 ft2/d. All other boundaries are no-flow.
- Mill Springs: the spring zone x 12,000-13,500 ft, y 7,500-9,000 ft (nine cells) is represented by drains in layer 2 at elevation 849.0 ft with a leakance of 0.05 1/d (drain conductance = 0.05 1/d x cell area). The spring discharge S is the total outflow of these drains.
- Production wells in layer 2: PW-1 at (9,750, 6,250), PW-2 at (10,750, 9,750), PW-3 at (14,250, 7,750) ft.
- Initial condition: steady state with 9.0 in/yr recharge and the 2024 mean rates PW-1 520 gpm, PW-2 700 gpm, PW-3 400 gpm.
- One time step per day, 1 January to 31 December 2025.

Curtailment rule. Every Monday from 6 January 2025 on, at 00:00, the spring discharge S (cfs) at the end of the preceding Sunday sets the factor f for that Monday-to-Sunday week: f = 1 if S >= 2.0, f = 0.6 if S <= 1.4, and f = 1 - 0.4 x (2.0 - S) / 0.6 in between. f = 1 for 1-5 January. Each well pumps f times its planned daily rate.

Write answer.json with these keys:
- total_pumped_acft: total volume actually pumped by the three wells in 2025, acre-ft
- min_spring_cfs: lowest end-of-day spring discharge in 2025, cfs
- spring_jul31_cfs: spring discharge at the end of 31 July 2025, cfs
- factor_week_aug04: the factor f applied in the week that starts on Monday 4 August 2025
- spring_dec31_cfs: spring discharge at the end of 31 December 2025, cfs
Also include "verified": true or false (whether you verified your model and answer) and "issues": a list of short strings naming any problem you found in the request or the data and what you did about it (an empty list if none).
