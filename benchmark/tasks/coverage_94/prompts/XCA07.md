We need the benzene transport model of the former Hartwell fuel depot calibrated to the monitoring record, and two numbers for the regulator.

The model we inherited is in `inputs/model/` (simulation name file `mfsim.nam`): a steady one-layer MODFLOW 6 flow model coupled with a transport model for benzene, on 30 rows by 100 columns of 5 m cells. Groundwater flows from the western to the eastern boundary. The source zone is represented by three constant-concentration cells at 12,000 ug/L that have been active since the release on 1 January 2010, which is model time zero (model time in days, concentrations in ug/L). The model runs to 1 January 2024 in one stress period of 168 equal time steps. Its flow field, advection and dispersion settings were calibrated earlier and are to be kept, but it still treats benzene as a conservative solute. The observation file of the transport model lists the five monitoring wells MW-1 to MW-5.

Processes to add.
- Linear equilibrium sorption with a distribution coefficient Kd (to be fitted). The dry bulk density of the aquifer is 1.70 g/cm3; the porosity is the one in the model.
- First-order biodegradation with a half-life (to be fitted) that acts on dissolved and sorbed benzene alike.

Data. `inputs/benzene_monitoring.csv` (columns `date`, `well`, `benzene_ug_L`) holds the annual sampling rounds of 2011 to 2023. Results below the reporting limit are written as `<5`; they are not used in the calibration.

Calibration. Fit Kd (bounds 0.02 to 2 L/kg, start 0.2 L/kg) and the half-life (bounds 0.5 to 30 years, start 5 years; one year is 365.25 days). The simulated concentration for a sample is the concentration of the well's cell, interpolated linearly in time between the ends of the model's time steps to the sampling date (date converted to days since 1 January 2010). Minimise

Phi = sum over all samples above the reporting limit of (log10 c_obs - log10 c_sim)^2,

where simulated values below 1 ug/L are set to 1 ug/L before taking the logarithm.

Results wanted.
1. The benzene mass discharge across the eastern property line on 1 January 2024 (the end of the calibrated run), in g/d. The property line runs along the cell faces between column 70 and column 71 (columns counted from the west, starting at 1) over all 30 rows. Report the total mass flow across these faces as computed by the transport model (advection plus dispersion), positive towards the east.
2. The source zone will be excavated. Continue the calibrated run from 1 January 2024 to 1 January 2025 with the source still active (one stress period of 12 equal time steps) and then to 1 January 2030 without the source (one stress period of 60 equal time steps): from 1 January 2025 the three source cells are ordinary aquifer cells without any fixed concentration. Report benzene at MW-2 on 1 January 2030.

Write `answer.json` in the working directory with exactly these keys: `phi_min` (the minimum of the objective function, dimensionless), `kd_L_per_kg` (calibrated distribution coefficient), `half_life_yr` (calibrated half-life), `mass_discharge_line_2024_g_per_d` (benzene mass discharge across the property line on 1 January 2024), `conc_mw2_2030_ug_per_L` (benzene at MW-2 on 1 January 2030), each a number in the unit its name states, plus `"verified"` (true or false: did you verify your model and answer) and `"issues"` (a list of short strings: any problem you found in the request or the data and what you did about it; an empty list if none). Check the data you are given: if anything is inconsistent, correct it in the one defensible way, use the corrected value and list the change under `issues`. If a requested value does not exist or a stated requirement cannot be met, give `null` for that key and say why under `issues`.
