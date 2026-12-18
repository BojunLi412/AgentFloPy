Compaction history at the Harbour Road site, 1990 to 2020

We run the levelling network of a coastal city. At our Harbour Road site an extensometer was installed only a few years ago, but the two nested piezometers there have been read every March and September since 1990. To extend the compaction history back to 1990 we would like a one-dimensional MODFLOW 6 model of the aquifer system at the site, driven by the measured water levels. Please build it and report the numbers listed at the end. Work in metres and days.

Site profile (elevations in m above sea level), modelled as one vertical column with a 1 m by 1 m footprint:
- upper aquifer, -10 to -35 m: sand, elastic skeletal specific storage 4e-6 1/m, porosity 0.30;
- aquitard, -35 to -65 m: marine clay, vertical hydraulic conductivity 2e-10 m/s, elastic skeletal specific storage 1.2e-5 1/m, porosity 0.45;
- lower aquifer, -65 to -115 m: the same sand as the upper aquifer, with thin interbeds of the same clay as the aquitard that add up to 6 m; these interbeds drain without delay.
The vertical hydraulic conductivity of the sand is 5 m/d. All units stay confined.

Model set-up. One layer for the upper aquifer, 15 layers of 2 m for the aquitard and one layer for the lower aquifer. Use the CSUB package with the head-based formulation (skeletal specific storage values constant in time). Every aquitard layer consists entirely of clay. Treat the clay of each aquitard layer, and the 6 m of interbeds in the lower aquifer, as a no-delay interbed of its cell, so that the slow drainage of the aquitard comes from the vertical flow between the layers. Include the compressibility of water (4.65e-10 1/Pa).

Water levels. `inputs/water_levels.csv` has one row per measurement: `date` (YYYY-MM-DD), `days` (days since the first measurement on 1990-03-15), `head_upper_m` and `head_lower_m` (head in the upper and in the lower aquifer, m above sea level). The head in each of the two aquifer layers follows its record and varies linearly in time between two measurements.

Starting state. At the first measurement the aquitard is in equilibrium with the two aquifers (steady vertical flow between them). No clay at the site had seen lower heads before: at the first measurement the preconsolidation head of the clay equals its head at that time, in every aquitard layer and in the interbeds.

Accuracy. Use time steps short enough that halving them changes the reported numbers by less than 0.5 %.

Report (all compaction is counted from the first measurement):
- compaction_total_mm: compaction of the whole profile from -10 to -115 m (both aquifers and the aquitard) at the last measurement, 2020-03-15, in mm;
- compaction_aquitard_mm: compaction of the aquitard alone at the last measurement, in mm;
- compaction_after_2008_low_mm: compaction of the whole profile that took place between the measurement of 2008-09-15 (the lowest water level on record) and the last measurement, in mm;
- days_to_150mm: number of days after the first measurement at which the compaction of the whole profile first reached 150 mm, by linear interpolation between the time steps just before and just after.

Write `answer.json` in the working directory with exactly these keys: `compaction_total_mm` (compaction of the whole profile at the last measurement, mm), `compaction_aquitard_mm` (compaction of the aquitard alone at the last measurement, mm), `compaction_after_2008_low_mm` (compaction of the whole profile between the measurement of 2008-09-15 and the last measurement, mm), `days_to_150mm` (days after the first measurement at which the compaction of the whole profile first reached 150 mm), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
